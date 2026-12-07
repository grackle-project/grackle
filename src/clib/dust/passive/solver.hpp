//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref dust::passive::Solver
///
//===----------------------------------------------------------------------===//

#ifndef DUST_PASSIVE_SOLVER_HPP
#define DUST_PASSIVE_SOLVER_HPP

#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::passive {

/// @brief core solver for the classic passive-scalar dust model
struct Solver {
  Solver();

  bool any_dust_rxn_rates() const noexcept { return true; }
  int n_dust_temps() const noexcept { return 1; }
};

}  // namespace dust::passive
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_PASSIVE_SOLVER_HPP