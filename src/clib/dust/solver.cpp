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

#include "dust/common/misc.hpp"
#include "dust/passive/solver.hpp"
#include "dust/multi_grain_species/solver.hpp"
#include "fortran_func_decls.h"
#include "grackle.h"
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

/// Calculate the dust-to-gas ratio for the passive/classic dust model
///
/// @param[in] metallicity 1d array of metallicities
/// @param[in] itmask The iteration-mask of the @p idx_range
/// @param[in] my_chemistry holds a number of configuration parameters.
/// @param[in] my_fields Specifies the field data.
/// @param[in] idx_range Specifies the current index-range
/// @param[out] dust2gas output buffer
static void fill_dust2gas_passive(const double* metallicity,
                                  const gr_mask_type* itmask,
                                  const chemistry_data& my_chemistry,
                                  const grackle_field_data& my_fields,
                                  IndexRange idx_range, double* dust2gas) {
  if (my_chemistry.use_dust_density_field == 1) {
    FortranView<const gr_float***> d(
        my_fields.density, my_fields.grid_dimension[0],
        my_fields.grid_dimension[1], my_fields.grid_dimension[2]);
    FortranView<const gr_float***> dust(
        my_fields.dust_density, my_fields.grid_dimension[0],
        my_fields.grid_dimension[1], my_fields.grid_dimension[2]);
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask[i] != MASK_FALSE) {
        // it may be faster to remove this branching
        dust2gas[i] =
            dust(i, idx_range.j, idx_range.k) / d(i, idx_range.j, idx_range.k);
      }
    }
  } else {
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      dust2gas[i] = my_chemistry.local_dust_to_gas_ratio * metallicity[i];
    }
  }
}

/// Calculate the dust-to-gas ratio for the chiaki multi-species dust model
///
/// @param[in] my_rates Holds assorted rate data and other internal
///     configuration info.
/// @param[in] my_fields Specifies the field data.
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves in a format that allows the values to be accessed
///     with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in] idx_range Specifies the current index-range
/// @param[out] dust2gas output buffer
static void fill_dust2gas_chiaki(
    const chemistry_data_storage& my_rates, const grackle_field_data& my_fields,
    const SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
    double* dust2gas) {
  // Add up all dust mass densities
  for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
    dust2gas[i] = 0.0;
  }

  const GrainSpeciesInfo* grain_species_info =
      my_rates.opaque_storage->grain_species_info;
  for (int grsp_i = 0; grsp_i < grain_species_info->n_species(); grsp_i++) {
    const GrainSpeciesInfoEntry& cur_grsp_info =
        grain_species_info->species_info()[grsp_i];
    const gr_float* grsp_density =
        sp_densities.contig1d_ptr(cur_grsp_info.species_idx);

    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      dust2gas[i] += grsp_density[i];
    }
  }

  FortranView<const gr_float***> d(
      my_fields.density, my_fields.grid_dimension[0],
      my_fields.grid_dimension[1], my_fields.grid_dimension[2]);
  for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
    dust2gas[i] /= d(i, idx_range.j, idx_range.k);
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

  const gr_mask_type anydust =
      (my_chemistry->dust_chemistry > 0) ? MASK_TRUE : MASK_FALSE;

  if (anydust == MASK_FALSE) {
    return;
  }

  const double dom = internalu_calc_dom_(internalu);
  const double dom_inv = 1. / dom;

  // a scratch buffer (with some refactoring, this can probably be removed)
  std::vector<double> gasgr_tdust(my_fields->grid_dimension[0]);

  // holds values of the interstellar radiation field
  std::vector<double> myisrf(my_fields->grid_dimension[0]);
  fill_isrf_buf(*my_chemistry, *my_fields, idx_range, myisrf.data());

  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);

  // 1d array of Hydrogen number densities
  // TODO(gold-standard): get rid of this buffer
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

  if (my_chemistry->dust_chemistry == 1) {
    // declare unused dummy variables
    GrainSpeciesCollection grain_sigma_per_gas_mass;
    GrainSpeciesCollection grain_kappa;
    GrainSpeciesCollection gas_grainsp_heatrate;

    // opacity coefficient for the dust
    std::vector<double> kappa_tot(my_fields->grid_dimension[0]);
    // holds the gas/dust heat transfer rates
    std::vector<double> gasgr(my_fields->grid_dimension[0]);

    // the use `itmask` over `itmask_metal` is currently required by
    // Photo-electric heating
    fill_dust2gas_passive(metallicity, itmask, *my_chemistry, *my_fields,
                          idx_range, dust2gas);

    // compute dust temperature and cooling due to dust
    calc_all_tdust_gasgr_1d(
        tgas, tdust, metallicity, dust2gas, nH.data(), gasgr_tdust.data(),
        itmask_metal, internalu, gasgr.data(), myisrf.data(), kappa_tot.data(),
        my_chemistry, my_rates, my_fields, sp_densities, idx_range,
        gas_grainsp_heatrate, logTlininterp_buf, grain_kappa);

    // this is the place where we would add dust opacity to alpha_continuum,
    // the continuum linear absorption coefficient
    // -> we explicitly don't add opacity in this solver. When Gen Chiaki was
    //    initially added the ability to add dust opacity for his
    //    multi-grain-species he added a comment regarding this mode:
    //    "dust opacity is overestimated at Td > 50 K. We better not include
    //    dust opacity."
    // -> if we do decide to add dust opacity to alpha_continuum in the future,
    //    we should be sure to double-check whether the opacity needs to be
    //    multiplied by the gas mass density or dust mass density

    // add edot contributions
    if (edot != nullptr) {
      // in the near future, we're probably going to hoist the relevant loop
      // out of the following function and place it right here
      dust_gas_edot::update_edot_dust_cooling_rate(
          edot, tgas, tdust, dust2gas, rhoH, itmask_metal, my_chemistry,
          idx_range, d, gasgr.data(), gas_grainsp_heatrate);

      dust_gas_edot::update_edot_dustsp_indepenent_rates(
          edot, dust2gas, tgas, rhoH, nelec_times_mH, itmask, my_chemistry,
          my_rates, idx_range, logTlininterp_buf, dom_inv, myisrf.data());
    }

    // try to compute chemical reaction rates (namely H2-formation on dust)
    if (rxn_rate_buf != nullptr) {
      lookup_dust_rxn_rates1d(idx_range, tdust, dust2gas, dom, itmask_metal,
                              my_chemistry, my_rates, my_fields, sp_densities,
                              logTlininterp_buf, *rxn_rate_buf,
                              grain_sigma_per_gas_mass);
    }
  } else if (my_chemistry->dust_chemistry == 2) {
    // declare unused dummy variables
    std::vector<double> kappa_tot(1);
    std::vector<double> gasgr(1);

    // buffers of intermediate quantities used within dust-routines (for
    // calculating quantites related to heating/cooling)
    // holds the geometric cross section per gas mass for actively evolved
    // species
    GrainSpeciesCollection grain_sigma_per_gas_mass =
        new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

    // opacity coefficients for each dust grain (the product of opacity
    // coefficient & gas mass density is the linear absortpion coefficient)
    GrainSpeciesCollection grain_kappa =
        new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

    // holds the gas/grain-species heat transfer rates
    GrainSpeciesCollection gas_grainsp_heatrate =
        new_GrainSpeciesCollection(my_fields->grid_dimension[0]);

    fill_dust2gas_chiaki(*my_rates, *my_fields, sp_densities, idx_range,
                         dust2gas);

    // dust temperature and cooling due to dust
    calc_all_tdust_gasgr_1d(
        tgas, tdust, metallicity, dust2gas, nH.data(), gasgr_tdust.data(),
        itmask_metal, internalu, gasgr.data(), myisrf.data(), kappa_tot.data(),
        my_chemistry, my_rates, my_fields, sp_densities, idx_range,
        gas_grainsp_heatrate, logTlininterp_buf, grain_kappa);

    // Add contributions from dust opacity to alpha_continuum, the continuum
    // linear absorption coefficient
    if (alpha_continuum != nullptr) {
      const double mh_local_var = constants::mH_grflt;
      int n_grain_species =
          my_rates->opaque_storage->grain_species_info->n_species();
      for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
        if (itmask_metal[i] != MASK_FALSE) {
          // right now, summing up the grain_kappa components and then updating
          // alpha_continuum *may* be marginally faster, but the current
          // approach is probably better in the long run
          // -> in order to cut down on temporary scratch buffers, we'll
          // probably
          //    want to add contributions to alpha_continuum as we compute
          //    the opacities for a given grain species
          double tmp = d(i, idx_range.j, idx_range.k) * dom * mh_local_var;
          for (int grsp_i = 0; grsp_i < n_grain_species; grsp_i++) {
            alpha_continuum[i] += grain_kappa.data[grsp_i][i] * tmp;
          }
        }
      }
    }

    // add edot contributions
    if (edot != nullptr) {
      // in the near-future, we're probably going to hoist the relevant logic
      // out of this function and update edot as we compute tdust for each
      // dust species
      dust_gas_edot::update_edot_dust_cooling_rate(
          edot, tgas, tdust, dust2gas, rhoH, itmask_metal, my_chemistry,
          idx_range, d, gasgr.data(), gas_grainsp_heatrate);

      dust_gas_edot::update_edot_dustsp_indepenent_rates(
          edot, dust2gas, tgas, rhoH, nelec_times_mH, itmask, my_chemistry,
          my_rates, idx_range, logTlininterp_buf, dom_inv, myisrf.data());
    }

    // compute chemical reaction rates (namely H2-formation on dust)
    if (rxn_rate_buf != nullptr) {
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
}

}  // namespace GRIMPL_NAMESPACE_DECL