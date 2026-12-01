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
#include "calc_all_tdust_gasgr_1d.hpp"
#include "inject_model/grain_metal_inject_pathways.hpp"
#include "opaque_storage.hpp"
#include "support/config.hpp"
#include "multi_grain_species/opac_calculator.hpp"
#include "passive/analytic_opac.hpp"
#include "support/status_reporting.hpp"

namespace GRIMPL_NAMESPACE_DECL {

void calc_all_tdust_gasgr_1d(
    double trad, const double* tgas, double* tdust, const double* metallicity,
    const double* dust2gas, const double* nh, double* gasgr_tdust,
    const gr_mask_type* itmask_metal, double coolunit, double* gasgr,
    const double* myisrf, double* kptot, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    IndexRange idx_range, GrainSpeciesCollection grain_temperatures,
    GrainSpeciesCollection gas_grainsp_heatrate,
    LnTLinInterpBuf logTlininterp_buf,
    InternalDustPropBuf internal_dust_prop_buf,
    GrainSpeciesCollection grain_kappa) {
  const int buf_len = my_fields->grid_dimension[0];

  // this is a short-term hack to help with consolidating tdust &
  // grain_temperatures into a single argument
  View<double**> tdust_view;
  if (my_chemistry->dust_chemistry == 1) {
    tdust_view = View<double**>(tdust, 1, buf_len);
  } else if (my_chemistry->dust_chemistry == 2) {
    const GrainSpeciesInfo* gsp_info =
        my_rates->opaque_storage->grain_species_info;
    GRIMPL_REQUIRE(gsp_info != nullptr, "sanity check!");
    int n_grain_species = gsp_info->n_species();
    tdust_view =
        View<double**>(grain_temperatures.data[0], n_grain_species, buf_len);
  } else {
    GR_INTERNAL_ERROR("SHOULD NOT BE REACHABLE");
  }

  calc_all_tdust_gasgr_1d(trad, tgas, tdust_view, metallicity, dust2gas, nh,
                          gasgr_tdust, itmask_metal, coolunit, gasgr, myisrf,
                          kptot, my_chemistry, my_rates, idx_range,
                          gas_grainsp_heatrate, logTlininterp_buf,
                          internal_dust_prop_buf, grain_kappa);
}

void calc_all_tdust_gasgr_1d(
    double trad, const double* tgas, View<double**> tdust,
    const double* metallicity, const double* dust2gas, const double* nh,
    double* gasgr_tdust, const gr_mask_type* itmask_metal, double coolunit,
    double* gasgr, const double* myisrf, double* kptot,
    chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
    IndexRange idx_range, GrainSpeciesCollection gas_grainsp_heatrate,
    LnTLinInterpBuf logTlininterp_buf,
    InternalDustPropBuf internal_dust_prop_buf,
    GrainSpeciesCollection grain_kappa) {
  const double mh_local_var = constants::mH_grflt;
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

    // log10kappa is a 2D array:
    // - it is composed of `buf_len` "contiguous rows" (i.e. there's a row for
    //   each cell in the current index-range)
    // - each contiguous "row" is composed of `n_log10Tdust_vals` values of
    //   `log10(kappa)` for a single species. To compute the opacity, we'll be
    //   interpolating these values with respect to the `log10Tdust_vals`
    std::vector<double> log10kappa_data_(n_log10Tdust_vals * buf_len);
    View<double**> log10kappa(log10kappa_data_.data(), buf_len,
                              n_log10Tdust_vals);

    // can we reuse gasgr_tdust? Or do we actually need to perform a fresh
    // allocation?
    std::vector<double> gasgr_tdust_sp(buf_len);

    for (int gsp_idx = 0; gsp_idx < n_grain_species; gsp_idx++) {
      const double* sigma_per_gas_mass =
          internal_dust_prop_buf.grain_sigma_per_gas_mass.data[gsp_idx];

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
      View<const double**> kappa(
          internal_dust_prop_buf.grain_dyntab_kappa.data[gsp_idx], buf_len,
          n_log10Tdust_vals);
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        if (itmask_metal[i] != MASK_FALSE) {
          for (int j = 0; j < n_log10Tdust_vals; j++) {
            log10kappa(i, j) = std::log10(kappa(i, j));
          }
        }
      }

      MultiGrainGrowthOpacCalc calculator(buf_len, n_log10Tdust_vals,
                                          dlog10Tdust, log10Tdust_vals,
                                          log10kappa.data());

      calc_tdust_1d(tdust.contig1d_ptr(gsp_idx), tgas, nh,
                    gasgr_tdust_sp.data(), mygisrf.data(), myisrf, itmask_metal,
                    trad, buf_len, grain_kappa.data[gsp_idx], idx_range,
                    calculator);
    }
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL
