//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Miscellaneous functionality
///
//===----------------------------------------------------------------------===//
#ifndef GRACKLE_DUST_MISC_HPP
#define GRACKLE_DUST_MISC_HPP

#include "grackle.h"
#include "fortran_func_decls.h"  // gr_mask_type
#include "field_adaptor.hpp"
#include "dust/calc_all_tdust_gasgr_1d.hpp"
#include "dust/multi_grain_species/calc_grain_size_increment_1d.hpp"
#include "dust/multi_grain_species/dust_props.hpp"
#include "support/index_helper.hpp"  // IndexHelper
#include "internal_types.hpp"
#include "internal_units.hpp"
#include "support/config.hpp"
#include "support/View.hpp"

namespace GRIMPL_NAMESPACE_DECL {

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
/// @param[in,out] internal_dust_prop_buf Holds scratch-space for holding
///     grain-specific information
inline void dust_related_props(
    gr_mask_type anydust, const double* tgas, const double* nH,
    const double* metallicity, const gr_mask_type* itmask,
    const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities,
    InternalGrUnits internalu, IndexRange idx_range,
    LnTLinInterpBuf logTlininterp_buf, double trad, double* dust2gas,
    View<double**> tdust, double* gasgr,
    GrainSpeciesCollection gas_grainsp_heatrate, double* kappa_tot,
    GrainSpeciesCollection grain_kappa, double* gasgr_tdust, double* myisrf,
    InternalDustPropBuf internal_dust_prop_buf) {
  // get relevant unit values
  double dom = internalu_calc_dom_(internalu);
  double coolunit = internalu.coolunit;

  // Compute grain size increment
  if (my_chemistry->dust_chemistry == 2) {
    grackle::impl::calc_grain_size_increment_1d(
        dom, idx_range, itmask_metal, my_chemistry,
        my_rates->opaque_storage->grain_species_info,
        my_rates->opaque_storage->inject_pathway_props, my_fields, sp_densities,
        internal_dust_prop_buf);
  }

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
                            kappa_tot, my_chemistry, my_rates, idx_range,
                            gas_grainsp_heatrate, logTlininterp_buf,
                            internal_dust_prop_buf, grain_kappa);
  }
}

// temporarily exists for compatability
inline void dust_related_props(
    gr_mask_type anydust, const double* tgas, const double* nH,
    const double* metallicity, const gr_mask_type* itmask,
    const gr_mask_type* itmask_metal, chemistry_data* my_chemistry,
    chemistry_data_storage* my_rates, grackle_field_data* my_fields,
    const SpeciesMultiView<const gr_float> sp_densities,
    InternalGrUnits internalu, IndexRange idx_range,
    LnTLinInterpBuf logTlininterp_buf, double trad, double* dust2gas,
    double* tdust, GrainSpeciesCollection grain_temperatures, double* gasgr,
    GrainSpeciesCollection gas_grainsp_heatrate, double* kappa_tot,
    GrainSpeciesCollection grain_kappa, double* gasgr_tdust, double* myisrf,
    InternalDustPropBuf internal_dust_prop_buf) {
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
  }

  dust_related_props(anydust, tgas, nH, metallicity, itmask, itmask_metal,
                     my_chemistry, my_rates, my_fields, sp_densities, internalu,
                     idx_range, logTlininterp_buf, trad, dust2gas, tdust_view,
                     gasgr, gas_grainsp_heatrate, kappa_tot, grain_kappa,
                     gasgr_tdust, myisrf, internal_dust_prop_buf);
}

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // GRACKLE_DUST_MISC_HPP
