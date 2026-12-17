//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref dust::dustless::Solver
///
//===----------------------------------------------------------------------===//

#ifndef DUST_DUSTLESS_SOLVER_HPP
#define DUST_DUSTLESS_SOLVER_HPP

#include "field_adaptor.hpp"
#include "full_rxn_rate_buf.hpp"
#include "internal_units.hpp"
#include "lnT_prep.hpp"
#include "support/config.hpp"
#include "support/index_helper.hpp"
#include "support/View.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::dustless {

/// @brief core solver modelling the absence of dust
///
/// This is a `DustSolverType`. For a more details, see the docstring of
/// @ref DustSolver
struct Solver {
  Solver() = default;

  // Methods of the DustSolverType Interface
  // ---------------------------------------
  // The source of truth for the interfaces and documentation of these methods
  // can found within the declaration of DustSolver

  bool any_dust_rxn_rates() const noexcept { return false; }
  int n_dust_temps() const noexcept { return 0; }

  void lookup_dust_rxn_rates1d(
      IndexRange idx_range, View<const double**> tdust, const double* dust2gas,
      double dom, const gr_mask_type* itmask_metal,
      chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
      grackle_field_data* my_fields,
      SpeciesMultiView<const gr_float> sp_densities,
      LnTLinInterpBuf logTlininterp_buf, FullRxnRateBuf rxn_rate_buf,
      GrainSpeciesCollection grain_sigma_per_gas_mass) const {
    // do nothing!
  }

  void calc_all_tdust_gasgr_1d(
      const double* tgas, View<double**> tdust, const double* metallicity,
      const double* dust2gas, const double* nh, double* gasgr_tdust,
      const gr_mask_type* itmask_metal, InternalGrUnits internalu,
      double* gasgr, const double* myisrf, double* kptot,
      chemistry_data* my_chemistry, chemistry_data_storage* my_rates,
      const grackle_field_data* my_fields,
      SpeciesMultiView<const gr_float> sp_densities, IndexRange idx_range,
      GrainSpeciesCollection gas_grainsp_heatrate,
      LnTLinInterpBuf logTlininterp_buf,
      GrainSpeciesCollection grain_kappa) const {
    // do nothing!
  }
};

}  // namespace dust::dustless
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_DUSTLESS_SOLVER_HPP