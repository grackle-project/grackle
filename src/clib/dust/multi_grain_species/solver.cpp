//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref dust::multi_grain_species::Solver
///
//===----------------------------------------------------------------------===//

#include <cfloat>  // DBL_MAX

#include "dust/calc_tdust_1d.hpp"
#include "dust/multi_grain_species/opac_calculator.hpp"
#include "dust/multi_grain_species/solver.hpp"
#include "dust/multi_grain_species/SizeIncrementCalc.hpp"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "interpolate.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::multi_grain_species {

Expected<Solver, Error> Solver::create(
    const chemistry_data& my_chemistry,
    const GrainSpeciesInfo* grain_species_info) {
  if (grain_species_info == nullptr) {
    return Unexpected(Error::msg_literal(
        "grain_species_info must be provided for dust_chemistry = 2"));
  }

  Solver out;
  out.n_dust_species_ = grain_species_info->name_map().size();
  return out;
}

void Solver::lookup_dust_rxn_rates1d(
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

  // h2dust is the buffer that gets filled with the rate for forming
  // molecular hydrogen on dust grains
  double* h2dust = FullRxnRateBuf_h2dust(&rxn_rate_buf);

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
                                           my_chemistry, my_fields, n_pathways,
                                           scratch_buf.data());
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
      const double* sigma_per_gas_mass = grain_sigma_per_gas_mass.data[gsp_idx];

      // compute the growth rate at each location in idx_range
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        if (itmask_metal[i] != MASK_FALSE) {
          // calculate the factor that depends on the limiting reactant
          double limiting_factor = DBL_MAX;  // <- max finite value
          for (int ingred_idx = 0; ingred_idx < n_ingred; ingred_idx++) {
            limiting_factor =
                std::fmin(limiting_factor,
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

void Solver::calc_all_tdust_gasgr_1d(
    const double* tgas, View<double**> tdust, const double* metallicity,
    const double* dust2gas, const double* nh, double* gasgr_tdust,
    const gr_mask_type* itmask_metal, InternalGrUnits internalu, double* gasgr,
    const double* myisrf, double* kptot, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, const grackle_field_data* my_fields,
    SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
    GrainSpeciesCollection gas_grainsp_heatrate,
    LnTLinInterpBuf logTlininterp_buf,
    GrainSpeciesCollection grain_kappa) const {
  const double mh_local_var = constants::mH_grflt;
  const double trad = internalu_calc_Tcmb_(internalu);
  const double coolunit = internalu.coolunit;
  const int buf_len = tdust.extent(1);
  std::vector<double> mygisrf(buf_len);

  const GrainSpeciesInfo* gsp_info =
      my_rates->opaque_storage->grain_species_info;
  GRIMPL_REQUIRE(gsp_info != nullptr, "sanity check!");
  int n_grain_species = gsp_info->n_species();

  const GrainMetalInjectPathways* inject_pathway_props =
      my_rates->opaque_storage->inject_pathway_props;
  GRIMPL_REQUIRE(inject_pathway_props != nullptr, "sanity check!");

  // local variables to hold relevant information for kappa interpolation
  double dlog10Tdust =
      inject_pathway_props->log10Tdust_interp_props.parameter_spacing[0];
  const double* log10Tdust_vals =
      inject_pathway_props->log10Tdust_interp_props.parameters[0];
  int n_log10Tdust_vals = static_cast<int>(
      inject_pathway_props->log10Tdust_interp_props.dimension[0]);

  // buffer to temporarily hold the geometric cross-section of a dust grain
  // species per unit gas mass of each grain species
  std::vector<double> sigma_per_gas_mass(buf_len);

  // kappa and log10kappa are 2D arrays:
  // - it is composed of `buf_len` "contiguous rows" (i.e. there's a row for
  //   each cell in the current index-range)
  // - each contiguous "row" is composed of `n_log10Tdust_vals` values of
  //   `kappa` & `log10(kappa)` for a single species. To compute the opacity,
  //   we'll be interpolating these values with respect to the
  //   `log10Tdust_vals`
  std::vector<double> kappa_data_(n_log10Tdust_vals * buf_len);
  View<double**> kappa(kappa_data_.data(), buf_len, n_log10Tdust_vals);
  std::vector<double> log10kappa_data_(n_log10Tdust_vals * buf_len);
  View<double**> log10kappa(log10kappa_data_.data(), buf_len,
                            n_log10Tdust_vals);

  // allocate scratch-space for computing sigma_per_gas_mass * kapp
  int state_scratch_size =
      SizeIncrementCalc::num_state_scratch_buf_entries(buf_len);
  int tot_scratch_size =
      SizeIncrementCalc::num_calc_scratch_buf_entries(buf_len) +
      state_scratch_size;
  std::vector<double> scratch_buf(tot_scratch_size);

  // can we reuse gasgr_tdust? Or do we actually need to perform a fresh
  // allocation?
  std::vector<double> gasgr_tdust_sp(buf_len);

  SizeIncrementCalc size_incr_calculator(
      idx_range, itmask_metal, my_chemistry, my_fields,
      inject_pathway_props->n_pathways, scratch_buf.data());
  double* calc_scratch_buf = scratch_buf.data() + state_scratch_size;

  for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
    // compute sigma_per_gas_mass & opacity table

    const GrainSpeciesInfoEntry& cur_gsp_info =
        gsp_info->species_info()[gsp_idx];

    size_incr_calculator.calc_props(
        my_chemistry->grain_growth, itmask_metal,
        inject_pathway_props->n_pathways, my_fields->grid_dimension, idx_range,
        my_fields->density, sp_densities.contig1d_ptr(cur_gsp_info.species_idx),
        cur_gsp_info.bulk_density_cgs, gsp_idx, *inject_pathway_props,
        sigma_per_gas_mass.data(), kappa.data(), calc_scratch_buf);

    // Calculate heating from interstellar radiation field
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        mygisrf[i] = my_rates->gamma_isrf2 * sigma_per_gas_mass[i];
      }
    }

    // Look up gas to grain heat transfer rates
    double* gasgr_sp = gas_grainsp_heatrate.data[gsp_idx];
    double fac = coolunit / mh_local_var;
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        double fv2k =
            my_rates->gas_grain2[logTlininterp_buf.indixe[i] - 1] +
            logTlininterp_buf.tdef[i] *
                (my_rates->gas_grain2[logTlininterp_buf.indixe[i] + 1 - 1] -
                 my_rates->gas_grain2[logTlininterp_buf.indixe[i] - 1]);

        gasgr_sp[i] = fv2k * sigma_per_gas_mass[i];
        gasgr_tdust_sp[i] = gasgr_sp[i] * fac;
      }
    }

    // fill up log10kappa (with values for the current grain-speces) so that
    // we can create the appropriate opacity calculator
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        for (int j = 0; j < n_log10Tdust_vals; j++) {
          log10kappa(i, j) = std::log10(kappa(i, j));
        }
      }
    }

    MultiGrainGrowthOpacCalc opac_calculator(buf_len, n_log10Tdust_vals,
                                             dlog10Tdust, log10Tdust_vals,
                                             log10kappa.data());

    calc_tdust_1d(tdust.contig1d_ptr(gsp_idx), tgas, nh, gasgr_tdust_sp.data(),
                  mygisrf.data(), myisrf, itmask_metal, trad, buf_len,
                  grain_kappa.data[gsp_idx], idx_range, opac_calculator);
  }
}

}  // namespace dust::multi_grain_species
}  // namespace GRIMPL_NAMESPACE_DECL