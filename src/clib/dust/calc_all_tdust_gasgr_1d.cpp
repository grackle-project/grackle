//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the calc_all_tdust_gasgr_1d function
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// calc_all_tdust_gasgr_1d_g function from FORTRAN to C++

#include <vector>

#include "grackle.h"

#include "calc_tdust_1d.hpp"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "internal_units.hpp"
#include "opaque_storage.hpp"
#include "support/config.hpp"
#include "./solver.hpp"
#include "multi_grain_species/opac_calculator.hpp"
#include "multi_grain_species/SizeIncrementCalc.hpp"
#include "passive/analytic_opac.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {

void DustSolver::calc_all_tdust_gasgr_1d(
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

  if (my_chemistry->dust_chemistry == 1) {
    // Calculate heating from interstellar radiation field
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        mygisrf[i] = my_rates->gamma_isrf *
                     my_chemistry->local_dust_to_gas_ratio / dust2gas[i] *
                     metallicity[i];
      }
    }

    // Look up gas to grain heat transfer rates
    for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
      if (itmask_metal[i] != MASK_FALSE) {
        gasgr[i] =
            my_rates->gas_grain[logTlininterp_buf.indixe[i] - 1] +
            logTlininterp_buf.tdef[i] *
                (my_rates->gas_grain[logTlininterp_buf.indixe[i] + 1 - 1] -
                 my_rates->gas_grain[logTlininterp_buf.indixe[i] - 1]);

        gasgr_tdust[i] =
            (dust2gas[i] / metallicity[i]) * gasgr[i] * coolunit / mh_local_var;
      }
    }

    // Compute dust temperature
    AnalyticOpacCalc calculator(Tdust_detail::passive_dust_model_T_sublimation);
    calc_tdust_1d(tdust.contig1d_ptr(0), tgas, nh, gasgr_tdust, mygisrf.data(),
                  myisrf, itmask_metal, trad, buf_len, kptot, idx_range,
                  calculator);
  } else {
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
          inject_pathway_props->n_pathways, my_fields->grid_dimension,
          idx_range, my_fields->density,
          sp_densities.contig1d_ptr(cur_gsp_info.species_idx),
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

      calc_tdust_1d(tdust.contig1d_ptr(gsp_idx), tgas, nh,
                    gasgr_tdust_sp.data(), mygisrf.data(), myisrf, itmask_metal,
                    trad, buf_len, grain_kappa.data[gsp_idx], idx_range,
                    opac_calculator);
    }
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL
