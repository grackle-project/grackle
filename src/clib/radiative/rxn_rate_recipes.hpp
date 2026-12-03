//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// declares/defines logic pertaining to calculation of photo reaction rates
///
//===----------------------------------------------------------------------===//

#ifndef RADIATIVE_RXN_RATE_RECIPES_HPP
#define RADIATIVE_RXN_RATE_RECIPES_HPP

#include "field_adaptor.hpp"
#include "fortran_func_decls.h"  // gr_mask_type <- todo: fixme
#include "grackle.h"
#include "radiative/photo_rate_storage.hpp"
#include "support/config.hpp"
#include "support/error.hpp"
#include "support/expected.hpp"
#include "support/FrozenKeyIdxBiMap.hpp"
#include "support/index_helper.hpp"

#include <vector>
#include <utility>  // std::pair

namespace GRIMPL_NAMESPACE_DECL {
namespace radiative {

// this LUT is meant to be VERY temporary
struct ExternalRadiativeLUT {
  enum {
    HI_ionization_rate,
    HeII_ionization_rate,
    HeI_ionization_rate,
    HM_detachment_rate,
    H2II_dissociation_rate,
    H2I_ionization_rate,
    H2II_dissociative_ionization_rate,
    H2I_dissociation_rate,
    CI_ionization_rate,
    OI_ionization_rate,
    COI_dissociation_rate,
    OHI_dissociation_rate,
    H2OI_dissociation_rate,
  };
};

// like ExternalRadiativeLUT, this function is intended to have a very
// temporary existence
inline const gr_float* get_external_field(const grackle_field_data& my_fields,
                                          int id) {
  switch (id) {
    case ExternalRadiativeLUT::HI_ionization_rate:
      return my_fields.HI_ionization_rate;
    case ExternalRadiativeLUT::HeII_ionization_rate:
      return my_fields.HeII_ionization_rate;
    case ExternalRadiativeLUT::HeI_ionization_rate:
      return my_fields.HeI_ionization_rate;
    case ExternalRadiativeLUT::HM_detachment_rate:
      return my_fields.HM_detachment_rate;
    case ExternalRadiativeLUT::H2II_dissociation_rate:
      return my_fields.H2II_dissociation_rate;
    case ExternalRadiativeLUT::H2I_ionization_rate:
      return my_fields.H2I_ionization_rate;
    case ExternalRadiativeLUT::H2II_dissociative_ionization_rate:
      return my_fields.H2II_dissociative_ionization_rate;
    case ExternalRadiativeLUT::H2I_dissociation_rate:
      return my_fields.H2I_dissociation_rate;
    case ExternalRadiativeLUT::CI_ionization_rate:
      return my_fields.CI_ionization_rate;
    case ExternalRadiativeLUT::OI_ionization_rate:
      return my_fields.OI_ionization_rate;
    case ExternalRadiativeLUT::COI_dissociation_rate:
      return my_fields.COI_dissociation_rate;
    case ExternalRadiativeLUT::OHI_dissociation_rate:
      return my_fields.OHI_dissociation_rate;
    case ExternalRadiativeLUT::H2OI_dissociation_rate:
      return my_fields.H2OI_dissociation_rate;
    default:
      return nullptr;
  }
}

/// @brief Encodes recipes for computing radiative reaction rates
///
/// Direct construction of an object of this type will create an object
/// containing no recipes that won't handle any calculations.
///
/// To construct a new object, see @ref prepare_recipes
///
/// Motivation
/// ----------
/// The central premise of this type is to make it easy to quickly iterate over
/// all of the different
///
/// Design Decisions
/// ----------------
/// At the moment, this type is responsible for tracking the recipes and then
/// performing the calculations using the recipes (rather than splitting up
/// this logic). This choice was made out of convenience (i.e. primarily to
/// keep the class simpler), and we may need to be revisited in the future
///
/// Future Thoughts
/// ---------------
/// At the moment, this doesn't encode logic pertaining to self-shielding
/// adjustments, but we should revisit that choice in the future.
class RxnRateRecipes {
  struct RxnRateRecipeEntry {
    /// the id of the rate that this is a recipe for
    int rate_id;

    /// indicates whether the reaction involves a metal species
    bool involves_metal;

    /// indicates whether we use a value from the UV background
    bool use_bkg;

    /// indicates the id of the external field
    ///
    /// @note a value of -1 indicates that an external field isn't used
    int external_field_id;
  };

  // for performance reasons (i.e. to reduce branching), it might make sense
  // to decompose this into 2 sequences:
  // 1. rates explicitly ignoring external fields
  // 2. rates using external fields
  // Then we could remove the branching from the for-loops
  std::vector<RxnRateRecipeEntry> entries_;

  // this external friend function is primary approach for preparing recipes
  friend Expected<std::pair<RxnRateRecipes, FrozenKeyIdxBiMap>, Error>
  prepare_recipes(chemistry_data& my_chemistry);

public:
  /// fetch the external field id for externally provided HI_ionization_rate
  /// If no such field is expected, this method returns a negative value
  ///
  /// @note
  /// This is a short-term solution to maintain consistent masking behavior
  /// when coupling RT. In the near future, we should be able to remove this
  /// method
  int try_external_HI_ionization_rate_field_id() const {
    // while we could precompute/cache the result of this function during
    // construction, it probably won't make a huge difference (since
    // PhotoRxnLUT::k24 is currently the very first entry)
    for (const RxnRateRecipeEntry& entry : entries_) {
      if (entry.rate_id == PhotoRxnLUT::k24) {
        return (entry.external_field_id >= 0) ? entry.external_field_id : -1;
      }
    }
    return -1;
  }

  /// This routine fills buffers of rates for all photo reactions in the
  /// specified index range.
  ///
  /// @param[in] idx_range Specifies the current index-range
  /// @param[in] itmask Specifies the general iteration-mask of the @p idx_range
  ///     for this calculation.
  /// @param[in] itmask_metal Specifies the metal_chemistry iteration-mask of
  ///     the @p idx_range for this calculation.
  /// @param[in] uvb_rates holds photo rates interpolated from uvb tables
  /// @param[in] my_fields Specifies the field data.
  /// @param[out] kph_buf points to all of the photo rate buffers
  void setup_photo_rate_buffers(IndexRange idx_range,
                                const gr_mask_type* itmask,
                                const gr_mask_type* itmask_metal,
                                const PhotoRateStorage& uvb_rates,
                                const grackle_field_data& my_fields,
                                double* const* kph_buf) const {
    const int* layout_left_extents = my_fields.grid_dimension;
    int f_offset = layoutleft_3D_index_to_1D_(layout_left_extents, 0,
                                              idx_range.j, idx_range.k);

    for (const RxnRateRecipeEntry& entry : entries_) {
      const gr_mask_type* cur_itmask =
          (entry.involves_metal) ? itmask_metal : itmask;
      double* dst = kph_buf[entry.rate_id];
      double scalar =
          (entry.use_bkg) ? uvb_rates.photo_rxn_rates[entry.rate_id] : 0.0;

      if (entry.external_field_id == -1) {
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          if (cur_itmask[i] != MASK_FALSE) {
            dst[i] = scalar;
          }
        }
      } else {
        const gr_float* external =
            get_external_field(my_fields, entry.external_field_id) + f_offset;
        for (int i = idx_range.i_start; i < idx_range.i_stop; i++) {
          if (cur_itmask[i] != MASK_FALSE) {
            // TODO(gold-standard): write as `dst[i] = scalar + external[i];`
            dst[i] = scalar;
            dst[i] += external[i];
          }
        }
      }
    }
  }
};

/// @brief prepare a @ref RxnRateRecipes object and a mapping of the names of
///     all used external fields
///
/// This function will also mutate the reaction-specific photo-rate parameters
/// in @ref chemistry_data if they weren't explicitly set
///
/// @note
/// I'm not personally a huge fan of mutating the photo-rate parameters, but
/// this is consistent with the way that @ref chemistry_data has historically
/// been handled
Expected<std::pair<RxnRateRecipes, FrozenKeyIdxBiMap>, Error> prepare_recipes(
    chemistry_data& my_chemistry);

}  // namespace radiative
}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // RADIATIVE_RXN_RATE_RECIPES_HPP