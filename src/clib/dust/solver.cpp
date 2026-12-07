//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the @ref DustSolver type
///
//===----------------------------------------------------------------------===//

#include <cfloat>  // DBL_MAX

#include "dust/passive/solver.hpp"
#include "dust/multi_grain_species/solver.hpp"
#include "grackle.h"
#include "dust/calc_all_tdust_gasgr_1d.hpp"
#include "dust/gas_heat_cool.hpp"
#include "dust/grain_species_info.hpp"
#include "dust/solver.hpp"
#include "field_adaptor.hpp"
#include "internal_types.hpp"
#include "lnT_prep.hpp"
#include "opaque_storage.hpp"
#include "support/expected.hpp"

namespace GRIMPL_NAMESPACE_DECL {

Expected<DustSolver, Error> DustSolver::create(
    const chemistry_data& my_chemistry,
    const GrainSpeciesInfo* grain_species_info) {
  // this may check may be overly defensive
  if (my_chemistry.dust_chemistry != 2 && grain_species_info != nullptr) {
    return Unexpected(Error::msg_literal(
        "grain_species_info should be a nullptr unless dust_chemistry = 2"));
  }

  switch (my_chemistry.dust_chemistry) {
    case 0:
      return DustSolver(dust::dustless::Solver());
    case 1:
      return DustSolver(dust::passive::Solver());
    case 2: {
      Expected<dust::multi_grain_species::Solver, Error> rslt =
          dust::multi_grain_species::Solver::create(my_chemistry,
                                                    grain_species_info);
      if (rslt.has_value()) {
        return DustSolver(std::move(rslt).value());
      } else {
        return Unexpected(rslt.error());
      }
    }
    default:
      return Unexpected(Error::msg_literal("unknown dust_chemistry value"));
  }
}

/// Calculate various dust related properties
///
/// @param[in] anydust Whether dust chemistry is enabled
/// @param[in] metallicity 1d array of metallicities
/// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
///     for this calculation.
/// @param[in] itmask_metal Specifies the metal/dust-specific iteration-mask of
///     the @p idx_range for this calculation.
/// @param[in] my_chemistry holds a number of configuration parameters.
/// @param[in] my_rates Holds assorted rate data and other internal
///     configuration info.
/// @param[in] my_fields Specifies the field data.
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves (if any) in a format that allows the values to be
///     accessed with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in] idx_range Specifies the current index-range
/// @param[out] dust2gas Holds the computed dust-to-gas ratio at each
///     location in the index range. In other words, this holds the dust mass
///     per unit gas mass (only used in certain configuration)
/// @param[out] myisrf a scratch buffer that may be used to record the
///     interstellar radiation field
static void dust_related_props(
    gr_mask_type anydust, const double* metallicity, const gr_mask_type* itmask,
    const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
    double* dust2gas, double* myisrf) {
  // Calculate dust to gas ratio AND interstellar radiation field
  // -> an earlier version of this logic would store values @ indices
  //    where `itmask_metal(i) .ne. MASK_FALSE`
  // -> this was undesirable, b/c these quantities are required for
  //    photo-electric heating, which can occur when
  //    `itmask_metal(i) .eq. MASK_FALSE` (we can revisit this choice
  //    later). Moreover, in most cases, these calculations will be
  //    faster when there is no branching

  if ((anydust != MASK_FALSE) || (my_chemistry->photoelectric_heating > 0)) {
    FortranView<const gr_float***> d(
        my_fields->density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);
    FortranView<const gr_float***> dust(
        my_fields->dust_density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    if (my_chemistry->dust_chemistry == 2) {
      // Add up all dust mass densities
      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        dust2gas[i] = 0.0;
      }

      const GrainSpeciesInfo* grain_species_info =
          my_rates->opaque_storage->grain_species_info;
      for (int grsp_i = 0; grsp_i < grain_species_info->n_species(); grsp_i++) {
        const GrainSpeciesInfoEntry& cur_grsp_info =
            grain_species_info->species_info()[grsp_i];
        const gr_float* grsp_density =
            sp_densities.contig1d_ptr(cur_grsp_info.species_idx);

        for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
          dust2gas[i] += grsp_density[i];
        }
      }

      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        dust2gas[i] /= d(i, idx_range.j, idx_range.k);
      }
    } else if (my_chemistry->use_dust_density_field == 1) {
      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        // REMINDER: use of `itmask` over `itmask_metal` is
        //   currently required by Photo-electric heating
        if (itmask[i] != MASK_FALSE) {
          // it may be faster to remove this branching
          dust2gas[i] = dust(i, idx_range.j, idx_range.k) /
                        d(i, idx_range.j, idx_range.k);
        }
      }
    } else {
      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        dust2gas[i] = my_chemistry->local_dust_to_gas_ratio * metallicity[i];
      }
    }
  }

  if ((anydust != MASK_FALSE) || (my_chemistry->photoelectric_heating > 1)) {
    if (my_chemistry->use_isrf_field > 0) {
      FortranView<const gr_float***> isrf_habing(
          my_fields->isrf_habing, my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        myisrf[i] = isrf_habing(i, idx_range.j, idx_range.k);
      }
    } else {
      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        myisrf[i] = my_chemistry->interstellar_radiation_field;
      }
    }
  }
}

void DustSolver::calc_Tdust_and_chem_contrib(
    double* edot, double* alpha_continuum, FullRxnRateBuf* rxn_rate_buf,
    double* dust2gas, View<double**> tdust, const double* tgas,
    const double* rhoH, const double* nelec_times_mH, const double* metallicity,
    const gr_mask_type* itmask, const gr_mask_type* itmask_metal,
    chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
    grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities,
    InternalGrUnits internalu, IndexRange idx_range,
    LnTLinInterpBuf logTlininterp_buf) const {
  // Reducing scratch space usage of chiaki multi-grain growth dust model:
  // - The function is currently structured to perform the following operations
  //   - compute dust-temperature/opacity/grain-properties
  //   - use opacity to update alpha_continuum
  //   - use properties to compute edot contributions
  //   - use properties to compute any rxn rates
  // - because the function is currently structured to perform each of the
  //   operation for all dust species before moving onto the next operation
  //   (and again performing the operation for all dust species), we need
  //   scratch space to retain all computed properties for each species
  // - instead, we should probably loop over dust species and then perform the
  //   above operations within the loop, but just for the current dust species
  // - this is going to take a little work, but could eliminate the vast
  //   majority of all scratch space (we probably want to retain a little
  //   scratch for better CPU performance)

  // Set flag for dust-related options

  const gr_mask_type anydust = (my_chemistry->dust_chemistry > 0 ||
                                my_chemistry->dust_recombination_cooling > 0)
                                   ? MASK_TRUE
                                   : MASK_FALSE;

  const bool single_species_dust_model = my_chemistry->dust_chemistry == 1;

  const double dom = internalu_calc_dom_(internalu);
  const double dom_inv = 1. / dom;

  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);

  // buffers of intermediate quantities used within dust-routines (for
  // calculating quantites related to heating/cooling)
  // holds the geometric cross section per gas mass for actively evolved species
  GrainSpeciesCollection grain_sigma_per_gas_mass =
      new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

  // opacity coefficients for each dust grain (the product of opacity
  // coefficient & gas mass density is the linear absortpion coefficient)
  GrainSpeciesCollection grain_kappa =
      new_GrainSpeciesCollection(my_fields->grid_dimension[0]);
  // closely related to grain_kappa
  std::vector<double> kappa_tot(my_fields->grid_dimension[0]);

  // holds the gas/grain-species heat transfer rates
  GrainSpeciesCollection gas_grainsp_heatrate =
      new_GrainSpeciesCollection(my_fields->grid_dimension[0]);
  // closely related to gas_grainsp_heatrate
  std::vector<double> gasgr(my_fields->grid_dimension[0]);

  // holds values of the interstellar radiation field
  std::vector<double> myisrf(my_fields->grid_dimension[0]);

  // 1d array of Hydrogen number densities
  // TODO: get rid of this buffer
  // -> accessing this buffer vs recomputing the value each time has a very
  //    small impact on rruntime
  // -> Getting rid of the buffer reduces cache complexity and simplifies logic
  //    (in fact, its plausible that getting rid of this could speed things up)
  std::vector<double> nH(my_fields->grid_dimension[0]);
  for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
    if (itmask[i] != MASK_FALSE) {
      nH[i] = rhoH[i] * dom;
    }
  }

  // a scratch buffer (with some refactoring, this can probably be removed)
  std::vector<double> gasgr_tdust(my_fields->grid_dimension[0]);

  // compute various dust properties
  dust_related_props(anydust, metallicity, itmask, itmask_metal, my_chemistry,
                     my_rates, my_fields, sp_densities, idx_range, dust2gas,
                     myisrf.data());

  // compute dust temperature and cooling due to dust
  if (anydust != MASK_FALSE) {
    calc_all_tdust_gasgr_1d(
        tgas, tdust, metallicity, dust2gas, nH.data(), gasgr_tdust.data(),
        itmask_metal, internalu, gasgr.data(), myisrf.data(), kappa_tot.data(),
        my_chemistry, my_rates, my_fields, sp_densities, idx_range,
        gas_grainsp_heatrate, logTlininterp_buf, grain_kappa);
  }

  // Add contributions from dust opacity to alpha_continuum, the continuum
  // linear absorption coefficient
  //
  // The original Fortran version of this logic had the following 2
  // comments:
  //    ! if (idspecies .eq. 0), dust opacity is overestimated at Td > 50 K
  //    ! We better not include dust opacity.
  // I think this comment explains why we aren't including dust contributions
  // in the classic single-species dust model
  if ((anydust != MASK_FALSE) && (!single_species_dust_model) &&
      (alpha_continuum != nullptr)) {
    const double mh_local_var = constants::mH_grflt;
    int n_grain_species =
        my_rates->opaque_storage->grain_species_info->n_species();
    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        // right now, summing up the grain_kappa components and then updating
        // alpha_continuum *may* be marginally faster, but the current approach
        // is probably better in the long run
        // -> in order to cut down on temporary scratch buffers, we'll probably
        //    want to add contributions to alpha_continuum as we compute
        //    the opacities for a given grain species
        double tmp = d(i, idx_range.j, idx_range.k) * dom * mh_local_var;
        for (int grsp_i = 0; grsp_i < n_grain_species; grsp_i++) {
          alpha_continuum[i] += grain_kappa.data[grsp_i][i] * tmp;
        }
      }
    }
  }

  if (edot != nullptr) {
    // Calculate dust cooling rate
    if (anydust != MASK_FALSE) {
      dust_gas_edot::update_edot_dust_cooling_rate(
          edot, tgas, tdust, dust2gas, rhoH, itmask_metal, my_chemistry,
          idx_range, d, gasgr.data(), gas_grainsp_heatrate);
    }

    // Photo-electric heating by UV-irradiated dust
    dust_gas_edot::update_edot_photoelectric_heat(
        edot, tgas, dust2gas, rhoH, nelec_times_mH, myisrf.data(), itmask,
        my_chemistry, my_rates->gammah, idx_range, dom_inv);

    // Electron recombination onto dust grains (eqn. 9 of Wolfire 1995)
    if (my_chemistry->dust_recombination_cooling > 0) {
      dust_gas_edot::update_edot_dust_recombination(
          edot, tgas, dust2gas, rhoH, nelec_times_mH, myisrf.data(), itmask,
          my_chemistry->local_dust_to_gas_ratio, logTlininterp_buf,
          my_rates->regr, idx_range, dom_inv);
    }
  }

  if (any_dust_rxn_rates() && rxn_rate_buf != nullptr) {
    // todo: we can do some refactoring when it comes to the chiaki mutlti
    //       grain growth model
    // -> in the current implementation, we are computing the values for the
    //    grain_sigma_per_gas_mass buffers more than once
    // -> more generally, in order to reduce the size/number of temporary
    //    buffers, we should probably integrate the logic
    lookup_dust_rxn_rates1d(idx_range, tdust, dust2gas, dom, itmask_metal,
                            my_chemistry, my_rates, my_fields, sp_densities,
                            logTlininterp_buf, *rxn_rate_buf,
                            grain_sigma_per_gas_mass);
  }

  // Free memory
  drop_GrainSpeciesCollection(&grain_sigma_per_gas_mass);
  drop_GrainSpeciesCollection(&grain_kappa);
  drop_GrainSpeciesCollection(&gas_grainsp_heatrate);
}

}  // namespace GRIMPL_NAMESPACE_DECL