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

#include "grackle.h"
#include "dust/calc_all_tdust_gasgr_1d.hpp"
#include "dust/gas_heat_cool.hpp"
#include "dust/grain_species_info.hpp"
#include "dust/multi_grain_species/SizeIncrementCalc.hpp"
#include "dust/solver.hpp"
#include "field_adaptor.hpp"
#include "internal_types.hpp"
#include "interpolate.hpp"
#include "lnT_prep.hpp"
#include "math/misc.hpp"
#include "opaque_storage.hpp"
#include "support/expected.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {

Expected<DustSolver, Error> DustSolver::create(
    const chemistry_data& my_chemistry,
    const GrainSpeciesInfo* grain_species_info) {
  bool any_dust_rxn_rates = my_chemistry.dust_chemistry > 0;

  // this may check may be overly defensive
  if (my_chemistry.dust_chemistry != 2 && grain_species_info != nullptr) {
    return Unexpected(Error::msg_literal(
        "grain_species_info should be a nullptr unless dust_chemistry = 2"));
  }

  if (!any_dust_rxn_rates) {
    return DustSolver();  // <- dustless mode!
  }

  DustSolver out;
  out.any_dust_rxn_rates_ = true;
  if (my_chemistry.dust_chemistry == 1) {
    out.n_dust_temps_ = 1;
  } else if (my_chemistry.dust_chemistry == 2) {
    if (grain_species_info == nullptr) {
      return Unexpected(Error::msg_literal(
          "grain_species_info must be provided for dust_chemistry = 2"));
    }
    out.n_dust_temps_ = grain_species_info->name_map().size();
  } else {
    return Unexpected(Error::msg_literal("unknown dust_chemistry value"));
  }

  return out;
}

// Some ideas for refactoring
// - we probably want to break the following function up into its constituent
//   parts.
// - If nothing else, it would be nice to more cleanly separate logic for the
//   different dust models (i.e. variants of the classic 1-field model and the
//   multi-grain-species model)
// - we may also want to give some thought to possibly grouping subsets of the
//   arguments that are only used for certain dust models.

void DustSolver::lookup_dust_rxn_rates1d(
    IndexRange idx_range, View<const double**> tdust, const double* dust2gas,
    double dom, const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    SpeciesMultiView<const gr_float> sp_densities,
    LnTLinInterpBuf logTlininterp_buf, FullRxnRateBuf rxn_rate_buf,
    GrainSpeciesCollection grain_sigma_per_gas_mass) const {
  const double dlogTdust =
      (std::log(my_chemistry->DustTemperatureEnd) -
       std::log(my_chemistry->DustTemperatureStart)) /
      (double)(my_chemistry->NumberOfDustTemperatureBins - 1);

  // we should probably enforce the following at initialization!
  GRIMPL_REQUIRE(my_chemistry->dust_species >= 0, "sanity-check!");

  // h2dust is the buffer that gets filled with the rate for forming
  // molecular hydrogen on dust grains
  double* h2dust = FullRxnRateBuf_h2dust(&rxn_rate_buf);

  if (my_chemistry->dust_species == 0) {
    const double logTdust_start = std::log(my_chemistry->DustTemperatureStart);
    const double logTdust_end = std::log(my_chemistry->DustTemperatureEnd);
    // construct a view the h2dust interpolation table
    FortranView<double**> h2dusta(my_rates->h2dust,
                                  my_chemistry->NumberOfTemperatureBins,
                                  my_chemistry->NumberOfDustTemperatureBins);

    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        // Assume dust melts at Tdust > DustTemperatureEnd, in the context of
        // computing the H2 formation rate
        //
        // important: at the time of writing, when using a generic dust
        // density field (i.e. my_chemistry->use_dust_density_field == 1),
        // we don't mutate that density field. This contrasts with Grackle's
        // behavior when tracking dust species fields.
        if (tdust(0, i) > my_chemistry->DustTemperatureEnd) {
          h2dust[i] = tiny8;
        } else {
          // Get log dust temperature

          double logTdust =
              fclamp(std::log(tdust(0, i)), logTdust_start, logTdust_end);

          // Find index into table and precompute interpolation values

          long long d_indixe = clamp(
              (long long)((logTdust - logTdust_start) / dlogTdust) + 1LL, 1LL,
              (long long)(my_chemistry->NumberOfDustTemperatureBins) - 1LL);
          double d_t1 = (logTdust_start + (d_indixe - 1) * dlogTdust);
          double d_t2 = (logTdust_start + d_indixe * dlogTdust);
          double d_tdef = (logTdust - d_t1) / (d_t2 - d_t1);

          // Get rate from 2D interpolation

          double dusti1 =
              h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe - 1) +
              (h2dusta(logTlininterp_buf.indixe[i], d_indixe - 1) -
               h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe - 1)) *
                  logTlininterp_buf.tdef[i];
          double dusti2 = h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe) +
                          (h2dusta(logTlininterp_buf.indixe[i], d_indixe) -
                           h2dusta(logTlininterp_buf.indixe[i] - 1, d_indixe)) *
                              logTlininterp_buf.tdef[i];
          h2dust[i] = dusti1 + (dusti2 - dusti1) * d_tdef;

          // Multiply by dust to gas ratio

          h2dust[i] = h2dust[i] * dust2gas[i];
        }
      }
    }

  } else {  // my_chemistry->dust_species > 0
    const double dlogtem = common_1D_rate_table_lnT_step(*my_chemistry);

    // The Fortran version of this function implicitly assumed that the
    // following condition was satisfied when my_chemistry->dust_species > 0
    // (we are just making it more explicit)
    GRIMPL_REQUIRE(my_chemistry->metal_chemistry == 1, "sanity-check!");

    FortranView<const gr_float***> d(
        my_fields->density, my_fields->grid_dimension[0],
        my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

    grackle::impl::GrainSpeciesInfo* gsp_info =
        my_rates->opaque_storage->grain_species_info;
    GRIMPL_REQUIRE(gsp_info != nullptr, "sanity check!");

    int n_grain_species = gsp_info->n_species();

    // Compute grain size increment (ideally, these values would be cached)
    {
      const GrainMetalInjectPathways* inject_pathway_props =
          my_rates->opaque_storage->inject_pathway_props;
      const int n_pathways = inject_pathway_props->n_pathways;

      int state_scratch_size = SizeIncrementCalc::num_state_scratch_buf_entries(
          my_fields->grid_dimension[0]);
      int tot_scratch_size = SizeIncrementCalc::num_calc_scratch_buf_entries(
                                 my_fields->grid_dimension[0]) +
                             state_scratch_size;

      std::vector<double> scratch_buf(tot_scratch_size);

      // Step 1: construct the size increment calculator
      SizeIncrementCalc size_incr_calculator(idx_range, itmask_metal,
                                             my_chemistry, my_fields,
                                             n_pathways, scratch_buf.data());
      double* calc_scratch_buf = scratch_buf.data() + state_scratch_size;

      for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
        const GrainSpeciesInfoEntry& cur_gsp_info =
            gsp_info->species_info()[gsp_idx];
        double bulk_density = cur_gsp_info.bulk_density_cgs;
        const gr_float* grsp_density =
            sp_densities.contig1d_ptr(cur_gsp_info.species_idx);

        size_incr_calculator.calc_props<false>(
            my_chemistry->grain_growth, itmask_metal,
            inject_pathway_props->n_pathways, my_fields->grid_dimension,
            idx_range, my_fields->density, grsp_density, bulk_density, gsp_idx,
            *inject_pathway_props, grain_sigma_per_gas_mass.data[gsp_idx],
            nullptr, calc_scratch_buf);
      }
    }

    // Look-up rate for H2 formation on dust
    // -------------------------------------
    // in this branch, we are effectively computing:
    //   h2dust[i]
    //     = ∑ₛ coef_fnₛ(Tgas[i], Tdustₛ[i]) * grain_sigma_per_gas_massₛ[i]
    // where, the "s" subscript corresponds to a dust species.
    //
    // In practice, `coef_fnₛ` is implemented through 2D interpolation
    // of tabulated values

    // load properties of the interpolation table
    InterpGridProps& interp_props =
        my_rates->opaque_storage->h2dust_grain_interp_props;

    // load the tables that we are interpolating over
    //
    // TODO: remove these local variables
    // - strictly speaking, these local variables are **NOT** necessary even
    //   now. They just exist for expositionary purposes
    // - we should only delete these local variables **AFTER** the struct
    //   members holding the values have better names
    // - both of the following:
    //     1. the choice to **ONLY** use silicate & carbonaceous coefficients
    //        for computing H2 formation rates (when several species are
    //        neither silicates nor carbonaceous)
    //     2. the choice of which coefficients to user for each grain species
    //   all seem a little strange (perhaps even questionable)... We go into
    //   more detail in a comment when we initialize the grain species
    //   information
    const double* h2rate_silicate_coef_table = my_rates->h2dustS;
    const double* h2rate_carbonaceous_coef_table = my_rates->h2dustC;

    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        double summed_h2dust = 0.0;
        for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
          const double* coef_table =
              gsp_info->species_info()[gsp_idx].h2dust_uses_carbonaceous_table
                  ? h2rate_carbonaceous_coef_table
                  : h2rate_silicate_coef_table;
          // take the natural log of the grain species's Temperature
          double logTdust = std::log(tdust(gsp_idx, i));
          double coef = interpolate_2d(
              logTdust, logTlininterp_buf.logtem[i], interp_props.dimension,
              interp_props.parameters[0], dlogTdust, interp_props.parameters[1],
              dlogtem, interp_props.data_size, coef_table);
          double sigma_per_gas_mass = grain_sigma_per_gas_mass.data[gsp_idx][i];
          summed_h2dust += coef * sigma_per_gas_mass;
        }
        h2dust[i] = summed_h2dust;
      }
    }

    // Compute net grain growth rates
    // ------------------------------
    double* const* grain_growth_rates =
        FullRxnRateBuf_grain_growth_bufs(&rxn_rate_buf);

    if (my_chemistry->grain_growth == 0) {
      // explicitly set the the grain growth rates to zero
      // -> this simplifies bookkeeping in other parts of the code. In other
      //    words, we are either using the chiaki dust model or we aren't
      // -> strictly speaking, skipping updates of dust grain species when
      //    grain_growth would be faster (especially in the context of the
      //    newton-raphson solver), but we really only support the chiaki
      //    dust-model without grain growth for the sake of debugging
      for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
        double* ptr = grain_growth_rates[gsp_idx];
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          // ignoring itmask_metal isn't great, but it's ok in this case because
          // the buffers are ALWAYS 0 (since growth is disabled)
          // -> the impetus for the bypassing the itmask_metal check was
          //    the fact that our tests keep on timing out on circleci
          ptr[i] = 0.0;
        }
      }
    } else if (my_chemistry->grain_growth == 1) {
      int64_t nratec_single_elem_arr[1] = {
          static_cast<int64_t>(my_chemistry->NumberOfTemperatureBins)};
      // NOTE: an earlier version of this logic included a large block of
      //       commented code that appeared to calculate growth rates for
      //       the MgSiO3 dust grain species
      //  - the block included a comment stating that
      //    "Formulation from Nozawa et al. (2003, 2012)"
      //  - importantly, this logic totally deviated from the highly
      //    standard logic that we currently use for computing growth rates
      //    MgSiO3 and all other grain species

      // iterate over the grain species
      for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
        //  get the number of ingredients for the current grain species &
        //  the actual ingredient list
        int n_ingred = gsp_info->species_info()[gsp_idx].n_growth_ingredients;
        const GrainGrowthIngredient* ingredient_l =
            gsp_info->species_info()[gsp_idx].growth_ingredients;

        // preload views of each ingredient's current mass density &
        // precompute the divisor divided by the mass density
        FortranView<const gr_float***>
            ingred_view[grackle::impl::max_ingredients_per_grain_species];
        double ingred_divisor[grackle::impl::max_ingredients_per_grain_species];

        for (int ingred_idx = 0; ingred_idx < n_ingred; ingred_idx++) {
          const gr_float* ptr =
              sp_densities.contig1d_ptr(ingredient_l[ingred_idx].species_idx);
          ingred_view[ingred_idx] = FortranView<const gr_float***>(
              ptr, my_fields->grid_dimension[0], my_fields->grid_dimension[1],
              my_fields->grid_dimension[2]);

          // load the particle mass for the current ingredient
          double mparticle_amu = ingredient_l[ingred_idx].mparticle_amu;
          // load the stoichiometric coefficient
          double coef = ingredient_l[ingred_idx].coef;
          ingred_divisor[ingred_idx] = std::pow(mparticle_amu, 1.5) * coef;
        }

        // preload the grain species's grain_sigma_per_gas_mass
        const double* sigma_per_gas_mass =
            grain_sigma_per_gas_mass.data[gsp_idx];

        // compute the growth rate at each location in idx_range
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          if (itmask_metal[i] != MASK_FALSE) {
            // calculate the factor that depends on the limiting reactant
            double limiting_factor = DBL_MAX;  // <- max finite value
            for (int ingred_idx = 0; ingred_idx < n_ingred; ingred_idx++) {
              limiting_factor = std::fmin(
                  limiting_factor,
                  ingred_view[ingred_idx](i, idx_range.j, idx_range.k) /
                      ingred_divisor[ingred_idx]);
            }
            // if ingredient_l is empty, set limiting_factor to 0
            limiting_factor *= (n_ingred > 0);

            // finally, we're ready to compute the rate
            double kd = interpolate_1d(
                logTlininterp_buf.logtem[i], nratec_single_elem_arr,
                interp_props.parameters[1], dlogtem, nratec_single_elem_arr[0],
                my_rates->grain_growth_rate);

            grain_growth_rates[gsp_idx][i] = kd * sigma_per_gas_mass[i] *
                                             d(i, idx_range.j, idx_range.k) *
                                             limiting_factor;
          }
        }  // idx_range loop
      }  // n_grain_species loop
    }
  }
}

/// Calculate various dust related properties
///
/// @todo
/// consider accepting `rhoH` instead of @p nH and computing the value of `nH`
/// just when we need it (to be clear, there's a chance that this plan may
/// not be entirely viable).
///
/// @param[in] anydust Whether dust chemistry is enabled
/// @param[in] tgas 1d array of gas temperature
/// @param[in] nH 1d array of Hydrogen number densities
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
/// @param[in] internalu Specifies Grackle's internal unit-system
/// @param[in] idx_range Specifies the current index-range
/// @param[in] logTlininterp_buf hold values for each location in @p idx_range
///     that are used to linearly interpolate tables with respect to the
///     natural log of @p tgas.
/// @param[in] trad Holds the CMB temperature at the current redshift
/// @param[out] dust2gas Holds the computed dust-to-gas ratio at each
///     location in the index range. In other words, this holds the dust mass
///     per unit gas mass (only used in certain configuration)
/// @param[out] tdust 2D view to hold the computed dust temperatures. In a
///     configuration where no dust temperatures are computed, this is an empty
///     view. Otherwise this be a view onto a buffer, and in that case, the
///     value of `tdust.extent(0)` depends on configuration:
///     - for a single-species dust-model this is `1`
///     - for a multi-grain species dust-model, this is the number of different
///       dust temperatures that are computed per cell
/// @param[out] gasgr, gas_grainsp_heatrate Grain/gas energy transfer rates may
///     be written to one of these variables, based on configuration
/// @param[out] kappa_tot, grain_kappa Opacity-related information may be
///     written to one of these variables, based on configuration
/// @param[in,out] gasgr_tdust A 1D array of that acts as a scratch buffer
///     (with some refactoring, this can probably be removed)
/// @param[in,out] myisrf a scratch buffer that may be used to temporarily
///     record the interstellar radiation field
static void dust_related_props(
    gr_mask_type anydust, const double* tgas, const double* nH,
    const double* metallicity, const gr_mask_type* itmask,
    const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities,
    InternalGrUnits internalu, IndexRange idx_range,
    LnTLinInterpBuf logTlininterp_buf, double trad, double* dust2gas,
    View<double**> tdust, double* gasgr,
    GrainSpeciesCollection gas_grainsp_heatrate, double* kappa_tot,
    GrainSpeciesCollection grain_kappa, double* gasgr_tdust, double* myisrf) {
  // get relevant unit values
  double coolunit = internalu.coolunit;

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

  // compute dust temperature and cooling due to dust
  if (anydust != MASK_FALSE) {
    calc_all_tdust_gasgr_1d(trad, tgas, tdust, metallicity, dust2gas, nH,
                            gasgr_tdust, itmask_metal, coolunit, gasgr, myisrf,
                            kappa_tot, my_chemistry, my_rates, my_fields,
                            sp_densities, idx_range, gas_grainsp_heatrate,
                            logTlininterp_buf, grain_kappa);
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
  const double rad_T = internalu_calc_Tcmb_(internalu);

  FortranView<gr_float***> d(my_fields->density, my_fields->grid_dimension[0],
                             my_fields->grid_dimension[1],
                             my_fields->grid_dimension[2]);

  // buffers of intermediate quantities used within dust-routines (for
  // calculating quantites related to heating/cooling)
  InternalDustPropBuf internal_dust_prop_buf = new_InternalDustPropBuf(
      my_fields->grid_dimension[0],
      GrainMetalInjectPathways_get_n_log10Tdust_vals(
          my_rates->opaque_storage->inject_pathway_props));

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
  dust_related_props(anydust, tgas, nH.data(), metallicity, itmask,
                     itmask_metal, my_chemistry, my_rates, my_fields,
                     sp_densities, internalu, idx_range, logTlininterp_buf,
                     rad_T, dust2gas, tdust, gasgr.data(), gas_grainsp_heatrate,
                     kappa_tot.data(), grain_kappa, gasgr_tdust.data(),
                     myisrf.data());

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
    // -> in the current implementation, lookup_dust_rates1d is needlessly
    //    refilling internal_dust_prop_buf. At the very least, we should make
    //    it possible to skip that
    // -> more generally, in order to reduce the size/number of temporary
    //    buffers, we should probably integrate the logic
    lookup_dust_rxn_rates1d(idx_range, tdust, dust2gas, dom, itmask_metal,
                            my_chemistry, my_rates, my_fields, sp_densities,
                            logTlininterp_buf, *rxn_rate_buf,
                            internal_dust_prop_buf.grain_sigma_per_gas_mass);
  }

  // Free memory
  drop_InternalDustPropBuf(&internal_dust_prop_buf);
  drop_GrainSpeciesCollection(&grain_kappa);
  drop_GrainSpeciesCollection(&gas_grainsp_heatrate);
}

}  // namespace GRIMPL_NAMESPACE_DECL