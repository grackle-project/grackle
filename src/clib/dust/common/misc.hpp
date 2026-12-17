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

#ifndef DUST_COMMON_MISC_HPP
#define DUST_COMMON_MISC_HPP

#include "grackle.h"
#include "support/config.hpp"
#include "support/index_helper.hpp"
#include "support/View.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Fill scratch buffer with interstellar radiation field values
///
/// @param[in] my_chemistry holds a number of configuration parameters.
/// @param[in] my_fields Specifies the field data.
/// @param[in] idx_range Specifies the current index-range
/// @param[out] myisrf a scratch buffer that may be used to record the
///     interstellar radiation field
inline void fill_isrf_buf(const chemistry_data& my_chemistry,
                          const grackle_field_data& my_fields,
                          IndexRange idx_range, double* myisrf) {
  if (my_chemistry.use_isrf_field > 0) {
    FortranView<const gr_float***> isrf_habing(
        my_fields.isrf_habing, my_fields.grid_dimension[0],
        my_fields.grid_dimension[1], my_fields.grid_dimension[2]);

    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      myisrf[i] = isrf_habing(i, idx_range.j, idx_range.k);
    }
  } else {
    for (int i = idx_range.i_start; i <= idx_range.i_end; i++) {
      myisrf[i] = my_chemistry.interstellar_radiation_field;
    }
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // DUST_COMMON_MISC_HPP