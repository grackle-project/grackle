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

#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::dustless {

/// @brief core solver modelling the absence of dust
struct Solver {
  Solver() = default;

  bool any_dust_rxn_rates() const noexcept { return false; }
  int n_dust_temps() const noexcept { return 0; }
};

}  // namespace dust::dustless
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_DUSTLESS_SOLVER_HPP