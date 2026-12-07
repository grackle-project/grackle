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

#ifndef DUST_MULTI_GRAIN_SPECIES_SOLVER_HPP
#define DUST_MULTI_GRAIN_SPECIES_SOLVER_HPP

#include "dust/grain_species_info.hpp"
#include "grackle.h"
#include "support/config.hpp"
#include "support/error.hpp"
#include "support/expected.hpp"

namespace GRIMPL_NAMESPACE_DECL {
namespace dust::multi_grain_species {

/// @brief core solver for chiaki multi-grain-species-solver
class Solver {
  /// number of dynamically evolved grain species
  int n_dust_species_;

  Solver() = default;  // <- only used by factory method

public:
  /// @brief factory method
  ///
  /// @param my_chemistry holds a number of configuration parameters
  /// @param grain_species_info Should only be provided if we're using the
  ///     Chiaki multi-grain-species dust model
  ///
  /// @note
  /// Passing a pre-built @p grain_species_info feels a little awkward. We
  /// probably want to rethink things in the future (it's not yet obvious what
  /// the best alternate is)
  static Expected<Solver, Error> create(
      const chemistry_data& my_chemistry,
      const GrainSpeciesInfo* grain_species_info);

  bool any_dust_rxn_rates() const noexcept { return true; }
  int n_dust_temps() const noexcept { return n_dust_species_; }
};

}  // namespace dust::multi_grain_species
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_MULTI_GRAIN_SPECIES_SOLVER_HPP