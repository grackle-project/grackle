//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares logic pertaining to adapting grackle_field_data to a more
/// convenient internal format
///
//===----------------------------------------------------------------------===//

#include "field_adaptor.hpp"
#include "opaque_storage.hpp"

namespace GRIMPL_NAMESPACE_DECL {

void FieldAdaptorManager::unsafe_reset_wrapped_ptr(
    const grackle_field_data& field_data,
    const chemistry_data_storage& my_rates) {
  field_data_ = &field_data;
  sp_kind_map_ = my_rates.opaque_storage->sp_kind_map;
  n_radiative_rxn_rates_ = 0;
  n_inject_pathways_ = 0;

  // the `assign` call overwrites the vector of pointers such that it has
  // a length of `size` and each element is a nullptr
  std::size_t size = MAX_EVOLVED_SPECIES_FIELDS;
  sp_arr_of_ptrs_.assign(size, nullptr);

  // handle primordial species (they get special treatment because the
  // grackle_field_data struct stores a separate pointer for each member)
  {
    IndexInterval1D bounds = sp_kind_map_.part_bounds(SpKind::PRIMORDIAL);
    int n = bounds.size();
    auto copy_to_table = [&](int id, gr_float* src) {
      if (id < n) {
        sp_arr_of_ptrs_[bounds.start + id] = src;
      }
    };

    for_each_primsp_dens(field_data_, copy_to_table);
  }

  // handle other kinds of species
  std::pair<SpKind, gr_float* const*> pairs[] = {
      {SpKind::METAL, field_data.dyn_metalsp_density},
      {SpKind::DUST, field_data.dyn_dustsp_density}};
  for (const std::pair<SpKind, gr_float* const*>& pair : pairs) {
    auto [kind, src] = pair;
    IndexInterval1D bounds = sp_kind_map_.part_bounds(kind);
    int n = bounds.stop - bounds.start;
    for (int id = 0; id < n; id++) {
      sp_arr_of_ptrs_[bounds.start + id] = src[id];
    }
  }
}

}  // namespace GRIMPL_NAMESPACE_DECL