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

#include "dust/multi_grain_species/solver.hpp"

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

}  // namespace dust::multi_grain_species
}  // namespace GRIMPL_NAMESPACE_DECL