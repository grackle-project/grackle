//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares the calc_all_tdust_gasgr_1d function
///
//===----------------------------------------------------------------------===//

// This file was initially generated automatically during conversion of the
// calc_all_tdust_gasgr_1d_g function from FORTRAN to C++

#ifndef DUST_CALC_ALL_TDUST_GASGR_1D_HPP
#define DUST_CALC_ALL_TDUST_GASGR_1D_HPP

#include "field_adaptor.hpp"
#include "fortran_func_decls.h"
#include "grackle.h"
#include "support/index_helper.hpp"
#include "internal_types.hpp"
#include "lnT_prep.hpp"
#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {

///  Calculate all dust temperature(s) and the gas to grain heat
///  transfer rate(s) (the latter is commonly called gasgr)
///
///  An argument could be made for directly using gasgr to compute
///  contributions to edot within this routine, rather than returning
///  the gasgr value(s). But that should be reconsidered in the future.
///
///  @note
///  We could significantly reduce the amount of buffer space allocated
///  within the routine.
///
/// @param[in]  trad CMB ratiation temperature
/// @param[in]  tgas 1D array to hold the computed gas temperatures
/// @param[out] tdust 2D view to hold the computed dust temperatures.
///     The value of `tdust.extent(0)` depends on configuration:
///     - for a single-species dust-model this is `1`
///     - for a multi-grain species dust-model, this is the number of different
///       dust temperatures that are computed per cell
/// @param[in]  metallicity 1D array to hold the computed metallicity
/// @param[in]  dust2gas Holds the pre-computed dust-to-gas ratio at each
///     location in the index range. In other words, this holds the dust mass
///     per unit gas mass (only used in certain configuration)
/// @param[in]  nh 1D array of hydrogen number densities
/// @param[in]  gasgr_tdust Array of gas-grain dust temperatures
/// @param[in]  itmask_metal Mask array indicating presence of metals
/// @param[in]  coolunit Cooling unit conversion factor
/// @param[out] gasgr Array of gas-grain heat transfer rates
/// @param[in]  myisrf Array of interstellar radiation field strengths
/// @param[out] kptot Array of total grain opacities
/// @param[in]  my_chemistry Pointer to chemistry data structure
/// @param[in]  my_rates Pointer to chemistry data storage structure
/// @param[in] my_fields Specifies the field data.
/// @param[in] sp_densities Specifies the densities of the various species
///     that Grackle evolves (if any) in a format that allows the values to be
///     accessed with the index lookup table. Wherever possible, data should be
///     be accessed through this argument, rather than with @p my_fields
/// @param[in]  idx_range Specifies the current index-range
/// @param[in]  gas_grainsp_heatrate Gas-grain species heat rate collection
/// @param[in]  logTlininterp_buf Scratch space used to temporarily hold values
///     for each location in @p idx_range .
/// @param[out]  grain_kappa Grain species opacity collection
///
/// @par History
/// modified: January, 2026 by Christopher Bignamini & Matthew Abruzzo; C++ port
void calc_all_tdust_gasgr_1d(
    double trad, const double* tgas, View<double**> tdust,
    const double* metallicity, const double* dust2gas, const double* nh,
    double* gasgr_tdust, const gr_mask_type* itmask_metal, double coolunit,
    double* gasgr, const double* myisrf, double* kptot,
    chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
    const grackle_field_data* my_fields,
    SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
    GrainSpeciesCollection gas_grainsp_heatrate,
    LnTLinInterpBuf logTlininterp_buf, GrainSpeciesCollection grain_kappa);

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_CALC_ALL_TDUST_GASGR_1D_HPP
