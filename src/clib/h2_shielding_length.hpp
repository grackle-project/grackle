//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Defines calc_h2_sobolev_shielding_length
///
//===----------------------------------------------------------------------===//

#ifndef H2_SHIELDING_LENGTH_HPP
#define H2_SHIELDING_LENGTH_HPP

#include <cmath>  // std::fabs, std::fmin, std::pow

#include "grackle.h"
#include "grackle_macros.h"  // tiny_fortran_val
#include "internal_units.hpp"
#include "support/config.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// Sums the density decrements from a zone to its 6 neighbors (directions in
/// which the density increases are excluded) and adds a small floor.
///
/// This is the denominator of the Sobolev-like length that is used when
/// H2_self_shielding == 1.
///
/// @param[in] my_fields Specifies the full 3D field data.
/// @param[in] i,j,k The index of the zone within the fields.
/// @param[in] density_factor Converts the densities in @p my_fields to the
///     proper densities that the solver works with (1 if they are proper).
///     Each density is converted before it is compared, so the result
///     (including the floor) is the one a field of proper densities gives.
///
/// @note
/// A neighbor that lies outside of the field arrays is skipped, as if the
/// density didn't decrease in that direction. A zone on the edge of the
/// arrays (i.e. when there isn't a layer of ghost zones) therefore only uses
/// the neighbors that exist.
inline double h2_sobolev_density_decrement(const grackle_field_data* my_fields,
                                           int i, int j, int k,
                                           gr_float density_factor) {
  const int* dim = my_fields->grid_dimension;
  const int index[3] = {i, j, k};
  const long long stride[3] = {1, dim[0],
                               static_cast<long long>(dim[0]) * dim[1]};
  const gr_float* d = my_fields->density + (i + stride[1] * j + stride[2] * k);
  const gr_float d_zone = d[0] * density_factor;

  double divrho = tiny_fortran_val;
  for (int axis = 0; axis < 3; axis++) {
    // first the neighbor at the higher index, then the one at the lower index
    const bool exists[2] = {index[axis] + 1 < dim[axis], index[axis] > 0};
    const long long offset[2] = {stride[axis], -stride[axis]};
    for (int side = 0; side < 2; side++) {
      if (exists[side]) {
        const gr_float d_neighbor = d[offset[side]] * density_factor;
        const double diff = d_neighbor - d_zone;
        // Exclude directions with (drho/ds > 0)
        if (diff < 0.) {
          divrho = divrho + diff;
        }
      }
    }
  }
  return divrho;
}

/// Computes the Sobolev-like H2 self-shielding length of every active zone
/// (this is the length used when H2_self_shielding == 1).
///
/// The solver reads the result through
/// grackle_field_data::H2_self_shielding_length (just like the lengths that
/// are supplied by the user when H2_self_shielding == 2).
///
/// @param[in] my_fields Specifies the full 3D field data. This must hold the
///     values provided by the caller of the solver (i.e. before the solver
///     converts any density to the proper frame).
/// @param[in] internalu Specifies Grackle's internal unit-system
/// @param[out] out A buffer with the same shape as the fields. The entry of
///     each active zone is overwritten (the other entries aren't touched).
///
/// @note
/// The length of a zone depends on the density of its neighbors. This is why
/// it's computed for the whole grid before calling the solver: the solver
/// converts one row of zones at a time between comoving and proper densities,
/// and its Newton-Raphson scheme operates on a view of a single zone.
///
/// @note
/// The values match the ones that the solver historically computed on the fly
/// (to within roundoff error):
/// - the density is converted to the proper frame before taking differences,
///   which matters for the floor in @ref h2_sobolev_density_decrement
/// - historically, the solver converted this length to cm with `xbase1`. It
///   converts the entries of H2_self_shielding_length with `uxyz`, which is
///   `xbase1 * a_value * a_units`. Hence the division down below.
inline void calc_h2_sobolev_shielding_length(
    const grackle_field_data* my_fields, InternalGrUnits internalu,
    gr_float* out) {
  const int* dim = my_fields->grid_dimension;
  const long long stride[3] = {1, dim[0],
                               static_cast<long long>(dim[0]) * dim[1]};

  // (the same factor that the solver applies to the density field)
  const gr_float density_factor =
      (internalu.extfields_in_comoving == 1)
          ? static_cast<gr_float>(std::pow(internalu.a_value, -3))
          : static_cast<gr_float>(1.);

  for (int k = my_fields->grid_start[2]; k <= my_fields->grid_end[2]; k++) {
    for (int j = my_fields->grid_start[1]; j <= my_fields->grid_end[1]; j++) {
      for (int i = my_fields->grid_start[0]; i <= my_fields->grid_end[0]; i++) {
        const long long zone = i + stride[1] * j + stride[2] * k;
        const gr_float d_zone = my_fields->density[zone] * density_factor;
        const double divrho =
            h2_sobolev_density_decrement(my_fields, i, j, k, density_factor);

        // (rho / divrho) is the Sobolev-like length in cell widths. The
        // result is capped at 1, in the units of grid_dx
        // -> grid_dx is converted to a double first: the product of 2
        //    gr_float values could overflow or underflow in single precision
        const double length =
            std::fmin(static_cast<double>(my_fields->grid_dx) * d_zone /
                          (2. * std::fabs(divrho)),
                      1.);

        out[zone] = static_cast<gr_float>(
            length / (internalu.a_value * internalu.a_units));
      }
    }
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // H2_SHIELDING_LENGTH_HPP
