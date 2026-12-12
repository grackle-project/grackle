//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements the @ref DustSolver type
///
//===----------------------------------------------------------------------===//

#include <cfloat>  // DBL_MAX

#include "grackle.h"
#include "dust/grain_species_info.hpp"
#include "dust/solver.hpp"
#include "support/expected.hpp"

namespace GRIMPL_NAMESPACE_DECL {

Expected<DustSolver, Error> DustSolver::create(
    const chemistry_data& my_chemistry,
    const GrainSpeciesInfo* grain_species_info) {
  // this may check may be overly defensive
  if (my_chemistry.dust_chemistry != 2 && grain_species_info != nullptr) {
    return Unexpected(Error::msg_literal(
        "grain_species_info should be a nullptr unless dust_chemistry = 2"));
  }

  switch (my_chemistry.dust_chemistry) {
    case 0:
      return DustSolver(dust::dustless::Solver());
    case 1:
      return DustSolver(dust::passive::Solver());
    case 2: {
      Expected<dust::multi_grain_species::Solver, Error> rslt =
          dust::multi_grain_species::Solver::create(my_chemistry,
                                                    grain_species_info);
      if (rslt.has_value()) {
        return DustSolver(std::move(rslt).value());
      } else {
        return Unexpected(rslt.error());
      }
    }
    default:
      return Unexpected(Error::msg_literal("unknown dust_chemistry value"));
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL