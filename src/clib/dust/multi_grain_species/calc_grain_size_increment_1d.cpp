//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Implements logic for computing grain species properrties derived from the
/// species's grain size increment
///
//===----------------------------------------------------------------------===//

#include "dust/multi_grain_species/calc_grain_size_increment_1d.hpp"

namespace GRIMPL_NAMESPACE_DECL {

SizeIncrementCalc::SizeIncrementCalc(IndexRange idx_range,
                                     const gr_mask_type* itmask,
                                     const chemistry_data* my_chemistry,
                                     grackle_field_data* my_fields,
                                     int n_pathways) {
  // Identify the set of pathways for which the max ratio b/t the
  // pathway's metal density and the total metal density exceeds a threshold.
  //
  // -> the max ratio is taken along idx_range
  // -> we repack the selected metal densities into a temporary buffer
  //
  // TODO: refactor calc_props to directly accept the list of selected injection
  // pathway indices so that we can skip the process of repacking.
  // -> repacking is mostly done for historical reasons (i.e. this logic was
  //    originally written in a Fortran dialect that didn't use pointers)
  //
  // TODO: for bitwise reproducibility, we should really be doing the same
  // threshold checking within calc_props.
  // -> We want to ensure that a Grackle calculation **NEVER** gives
  //    different results whether it process a bunch of zones or one zone at
  //    a time.
  // -> yes, for a low enough threshold, there won't be a physically meaningful
  //    difference in the results, but we don't want Grackle to give slightly
  //    different numbers based on how its called for a few reasons:
  //    1. It can be EXTREMELY frustrating for someone trying to debug an error
  //       in a simulation code.
  //    2. It can be annoying for constructing automated Grackle tests
  //    3. Slight differences in a calculation can be a fantasitc heuristic for
  //       discovering memory errors and other bugs. But, that requires our
  //       logic to provide bitwise reproducible results.

  constexpr gr_float threshold = 0.01;

  // loop avoids false-positives from clang-analyzer-core.uninitialized.Assign
  // -> and if there is an error, it should trigger a segmentation fault (or
  //    at least trigger a memory sanitizer error)
  for (int i = 0; i < max_num_pathways; i++) {
    selected_inj_path_idx_l_[i] = 32767;
  }

  // to be updated with the number of selected injection pathways
  n_selected_inj_paths_ = 0;

  // to be filled with the metal densities for the selected injection paths
  repacked_inj_path_metal_densities_.resize(my_fields->grid_dimension[0] *
                                            n_pathways);

  // do the work
  {
    FortranView<gr_float**> SN_metal(repacked_inj_path_metal_densities_.data(),
                                     my_fields->grid_dimension[0], n_pathways);

    FortranView<const gr_float***> metal(
        const_cast<const gr_float*>(my_fields->metal_density),
        my_fields->grid_dimension[0], my_fields->grid_dimension[1],
        my_fields->grid_dimension[2]);

    const gr_float* const* inject_pathway_metal_densities =
        get_inject_pathway_metal_density(my_chemistry, my_fields);

    // make arrays
    for (int count = 0; count < n_pathways; count++) {
      // when my_chemistry->multi_metals == 0, inj_path_metal_dens wraps
      // the same pointer as `metal`

      FortranView<const gr_float***> inj_path_metal_dens(
          inject_pathway_metal_densities[count], my_fields->grid_dimension[0],
          my_fields->grid_dimension[1], my_fields->grid_dimension[2]);

      // calculate the max ratio between inj_path_metal_dens and metal
      gr_float max_ratio = std::numeric_limits<gr_float>::lowest();
      for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
        gr_float cur_ratio = (inj_path_metal_dens(i, idx_range.j, idx_range.k) /
                              metal(i, idx_range.j, idx_range.k));
        max_ratio = std::fmax(cur_ratio, max_ratio);
      }

      selected_inj_path_idx_l_[n_selected_inj_paths_] = count;
      if (max_ratio > threshold) {
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          SN_metal(i, n_selected_inj_paths_) =
              inj_path_metal_dens(i, idx_range.j, idx_range.k);
        }
      } else {
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          SN_metal(i, n_selected_inj_paths_) = 0.0;
        }
      }
      n_selected_inj_paths_++;
    }
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL