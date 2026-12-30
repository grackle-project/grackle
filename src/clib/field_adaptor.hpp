//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/Defines logic pertaining to adapting grackle_field_data to a more
/// convenient internal format
///
//===----------------------------------------------------------------------===//

#ifndef FIELD_ADAPTOR_HPP
#define FIELD_ADAPTOR_HPP

#include <cstddef>
#include <tuple>
#include <vector>
#include "chem_model/species.hpp"
#include "grackle.h"
#include "LUT.hpp"
#include "support/config.hpp"
#include "support/index_helper.hpp"
#include "support/PartMap.hpp"
#include "support/status_reporting.hpp"
#include "support/View.hpp"

namespace GRIMPL_NAMESPACE_DECL {

/// maps a 3D index to the underlying 1D index of a contiguous memory buffer
/// "using a layout_left mapping policy." We assume 0-based indexing
///
/// "layout_left" is terminology adapted from the C++ standard:
/// - it refers to the idea that the leftmost extent/index has a stride of 1
///   and the sizes of strides increase as you go left to right
/// - this is the mapping used by default in fortran (note - we sill use
///   0-based indexing). It is sometimes called "column-major order"
///
/// @note
/// This may not be the best spot for this definition
inline int layoutleft_3D_index_to_1D_(const int* extent, int i, int j, int k) {
  return i + extent[0] * (j + extent[1] * k);
}

/// Invokes the specified function object @p f for each primordial species
/// density pointer tracked by @p fields
///
/// @param fields specifies a `grackle_field_data *` or a
///     `const grackle_field_data *`. It CANNOT be a nullptr
/// @param f the function object, to be invoked for each pointer.
///
/// The function signature should look like one of the following:
/// - `f(int i, const gr_float* p)`
/// - `f(int i, const gr_float*& p)`
/// - `f(int i, gr_float* p)`
/// - `f(int i, gr_float&* p)`
/// The last option is only allowed if @p fields is a pointer to a mutable
/// object (i.e. it has type `grackle_field_data *`, and NOT a type of
/// `const grackle_field_data *` )
///
/// @note
/// For less experienced devs: `gr_float*&` is a reference-to-pointer. If you
/// mutate the pointer address (e.g. assign a nullptr), the change will be
/// reflected in the @p fields argument.
template <class T, class Fn>
  requires(std::same_as<T, grackle_field_data*> ||
           std::same_as<T, const grackle_field_data*>)
inline void for_each_primsp_dens(T fields, Fn f) {
  GR_INTERNAL_REQUIRE(fields != nullptr, "sanity check failed!");

#define ENTRY_Primordial(NAME) f(PrimordialSpLUT::NAME, fields->NAME##_density);
#define ENTRY_Metal(NAME) /* ... */
#define ENTRY_Dust(NAME)  /* ... */
#define ENTRY(NAME, KIND) ENTRY_##KIND(NAME)
#include "field_data_evolved_species.def"
#undef ENTRY_Primordial
#undef ENTRY_Metal
#undef ENTRY_Dust
#undef ENTRY
}

/// This helper function essentially is used to make a kind of slice of an
/// instance of grackle_field_data
///
/// In more detail, each data-member of `dest` that hold spatial 3D data (i.e.
/// everything other than the "grid_*" members) is overwritten with:
/// - NULL if the corresponding pointer from src is NULL
/// - the pointer-addresses from src plus a constant offset.
inline void copy_offset_fieldmember_ptrs_(grackle_field_data* dest,
                                          const grackle_field_data* src,
                                          long long offset) {
// we use X-Macros to do this in 2 parts
// - both of them will use the following logic helper macro
#define GRIMPL_OFFSET_PTR_CPY(MEMBER_NAME)                                     \
  dest->MEMBER_NAME =                                                          \
      (src->MEMBER_NAME == NULL) ? NULL : src->MEMBER_NAME + offset;

  // part 1: handle species-field members that grackle can evolve

#define ENTRY_Primordial(SP_NAME) GRIMPL_OFFSET_PTR_CPY(SP_NAME##_density)
#define ENTRY_Metal(NAME) /* ... */
#define ENTRY_Dust(NAME)  /* ... */
#define ENTRY(NAME, KIND) ENTRY_##KIND(NAME)
#include "field_data_evolved_species.def"
#undef ENTRY_Primordial
#undef ENTRY_Metal
#undef ENTRY_Dust
#undef ENTRY

// part 2: modify all other field members
#define ENTRY(MEMBER_NAME, DUMMY_ARG) GRIMPL_OFFSET_PTR_CPY(MEMBER_NAME)
#include "field_data_misc_fdatamembers.def"
#undef ENTRY

  // Part 3: modify aggregated field slots
  std::tuple<gr_float* const*, gr_float**, int> packs[] = {
      {src->dyn_metalsp_density, dest->dyn_metalsp_density,
       GRIMPL_MAX_DYN_METALSP},
      {src->dyn_dustsp_density, dest->dyn_dustsp_density,
       GRIMPL_MAX_DYN_DUSTSP},
      {src->inject_pathway_metal_density, dest->inject_pathway_metal_density,
       GRIMPL_MAX_INJ_PATHWAYS},
      {src->radiative_rxn_rates, dest->radiative_rxn_rates,
       GRIMPL_MAX_EXT_RAD_RXN_RATES},
  };
  for (const auto& pack : packs) {
    auto [src_arr, dest_arr, len] = pack;
    for (int i = 0; i < len; i++) {
      dest_arr[i] = (src_arr[i] == nullptr) ? nullptr : src_arr[i] + offset;
    }
  }

#undef GRIMPL_OFFSET_PTR_CPY
}

/// This helper function is used to store store pointers corresponding to
/// contiguous chunks of a species density table within pointers of a
/// grackle_field_data struct.
///
/// The underlying assumption is that the species table is organized as a
/// (nelem_elem_per_species, SpLUT::NUM_ENTRIES) array, where the values of
/// a given species are all contiguous
///
/// @note
/// This should only be used as a temporary measure during initial
/// transcription. In the long-term, the full grackle_field_data struct is not
/// well suited to be the common container that all chemistry functions operate
/// on.
inline void copy_contigSpTable_fieldmember_ptrs_(
    grackle_field_data* my_fields, gr_float* species_table,
    long long nelem_per_species, const PartMap<SpKind>& sp_kind_map) {
  GRIMPL_REQUIRE(nelem_per_species > 0,
                 "The number of elements per species must exceed 0");

  // handle primordial species (they get special treatment because the
  // grackle_field_data struct stores a separate pointer for each member)
  {
    IndexInterval1D bounds = sp_kind_map.part_bounds(SpKind::PRIMORDIAL);
    int n = bounds.size();
    auto copy_from_table = [=](int id, gr_float*& dst) {
      if (id < n) {
        dst = &species_table[nelem_per_species * (bounds.start + id)];
      }
    };
    for_each_primsp_dens(my_fields, copy_from_table);
  }

  // handle other kinds of species
  std::pair<SpKind, gr_float**> pairs[] = {
      {SpKind::METAL, my_fields->dyn_metalsp_density},
      {SpKind::DUST, my_fields->dyn_dustsp_density}};
  for (const std::pair<SpKind, gr_float**>& pair : pairs) {
    auto [kind, dest] = pair;
    IndexInterval1D bounds = sp_kind_map.part_bounds(kind);
    int n = bounds.stop - bounds.start;
    for (int id = 0; id < n; id++) {
      dest[id] = &species_table[nelem_per_species * (bounds.start + id)];
    }
  }
}

/// @defgroup fadaptor_grp FieldAdaptorGroup
///
/// This group defines the "adaptor machinery" for providing access to
/// externally specified field data (namely the @ref SpeciesMultiView &
/// @ref MiscFieldAdaptor class templates). The basic premise is for Grackle's
/// core calculation routines through instances of this type (rather than
/// directly using @ref grackle_field_data).
///
/// At a high level:
/// - @ref SpeciesMultiView provides a View-like interface for accessing all
///   dynamically evolved species densities fields
/// - @ref MiscFieldAdaptor provides access to all of the miscellaneous fields
///   that are not dynamically evolved
/// - @ref FieldAdaptorManager is an ugly class that currently takes
///   responsibility for constructing @ref SpeciesMultiView and
///   @ref MiscFieldAdaptor
///
/// Both @ref SpeciesMultiView and @ref MiscFieldAdaptor share 2 common traits:
/// 1. Objects of these types are typically associated with a @ref IndexRange
///    object. The intent is to directly use the ``i`` indices of the
///    @ref IndexRange objects with the data accessed through these objects
///    - in configurations where Grackle operates on 2D or 3D data, any pointer
///      offsets from the `j` and `k` indices will already be baked into
///      internal will already be "baked into" the field data pointers tracked
///      by these objects
///    - this not only produces simpler code (i.e. we no longer need to use
///      multi-dimensional indices for field data and 1D indices for scratch
///      space), but is also a step towards facillitating more efficient
///      parallelism
/// 2. They each have a template parameter that is used to express intent about
///    whether accessed field data is mutable or not (and will produce a
///    compiler error if code is written to mutate data that should be
///    immutable).
///    - this generally won't have a direct impact on performance (at least for
///      our purposes), but is a very useful for authors to express intent about
///      code (and is a useful signal for reviewers).
///    - this is quite useful in a collaborative codebase. For example, if you
///      see a function signature that takes an argument that only provides
///      read-only access to field values, you can safely assume that the
///      function won't mutate any field data accessed through that object.
///      It's also a good signal for contributors (and reviewers) that if you
///      need to change the argument type inside to start letting you mutate a
///      field value in a given function may violate assumptions made in other
///      parts of the codebase.
///
/// Why not directly use grackle_field_data?
/// ========================================
/// One could reasonably ask "wouldn't it be simpler to just directly use the
/// @ref grackle_field_data type in all of grackle's core routines?"
///
/// Unfortunately, 2 properties of @ref grackle_field_data make it poorly
/// suited for our needs within Grackle's internal functions. The properties
/// include
/// 1. the lack of a strong distinction betwen the fields that Grackle
///    dynamically evolves and other fields (& a way to easily iterate over
///    fields in these categories)
/// 2. the fact that `grid_dimension`, `grid_start`, and `grid_end` data
///    members of @ref grackle_field_data are all pointers (rather than
///    3-element c-style arrays)
/// The fact that @ref grackle_field_data is a C struct doesn't help. The use of
/// constructors/destructors/other methods could be used to "paper over" the
/// challenges posed by other properties)
///
/// These properties pose a challenge in cases where we want to be able to
/// execute functions on either externally specified field data, on temporarily
/// allocated memory, or on a combination of data from both sources. This comes
/// up if we want to be able to implement implicit solvers. The only way to
/// accomodate this while primarily using @ref grackle_field_data as the
/// mechanism for aggregating data is to construct temporary internal
/// @ref grackle_field_data objects, copy over any external field pointers we
/// want to use, overwrite all relevant slots with temporary internal arrays,
/// and keep track of local copies of `grid_dimension`, `grid_start`, and
/// `grid_end` data members. All of this is significantly complicated if we
/// start thinking about supporting calculations on GPUs.
///
/// From a high-level design perspective, it also makes sense to avoid
/// internally passing around the @ref grackle_field_data struct since it
/// is fundamentally an interface datatype, which carries around certain design
/// requirements (namely backward compatibility and C compatibility), that we
/// don't necessarily want to serve as constrains on the internal design of
/// Grackle.
/** @{ */

/// @brief Acts as 2D view of all dynamically evolved species data.
///
/// In more detail:
/// - The first axis (i.e. the contiguous, fast axis), corresponds to the
///   spatial i index from an associated @ref IndexRange object. In grackle
///   configurations that handling multidimensional grids, the index offset for
///   the other axes (i.e. the j-axis and k-axis) should already be baked into
///   an object.
/// - The second axis (i.e. the slow axis) has an index for each dynamically
///   evolved Species.
///
/// Motivation
/// ----------
/// The plan is to transition to accessing dynamically evolved species data in
/// Grackle's core calculation routines through instances of this type (rather
/// than directly using @ref grackle_field_data).
///
/// We have explicitly chosen to create a type alias, rather than use
/// @brief Multi1DView to make it easier to update the underlying type in the
/// future. This might happen if we decide to copy the species data into a
/// contiguous 2D array (there are tradeoffs to such a choice, but it seems
/// like a net positive).
///
/// Other Thoughts
/// --------------
/// In the future we may want to consider renaming this type-alias and consider
/// tracking other dynamically evolved quantities within instances of this
/// type. At this time, specific internal energy is the only other quantity
/// (in the near future, it may contain density as we add better dust networks)
template <typename T>
using SpeciesMultiView = Multi1DView<T>;

namespace fadapt_detail {

/// @brief A lookuptable used associated with each unevolved, "normal" field,
///     tracked as an individual `gr_float*` pointer in @ref grackle_field_data
///
/// This LUT is **ONLY** intended as an implementation detail for implementing
/// the field adaptor machinery (it shouldn't be used ANYWHERE else)
struct MiscLUT_GrFlt {
  enum {
#define ENUMERATOR_NORMAL_UNEVOLVED(NAME) NAME,
#define ENUMERATOR_OTHER(NAME) /* ... */
#define ENTRY(NAME, KIND) ENUMERATOR_##KIND(NAME)
#include "field_data_misc_fdatamembers.def"
#undef ENUMERATOR_NORMAL_UNEVOLVED
#undef ENUMERATOR_OTHER
#undef ENTRY

    NUM_ENTRIES
  };
};

/// Invokes the specified function object @p f for each field pointer tracked
/// by @p fields with a counterpart int @ref MiscLUT_GrFlt
///
/// @param fields the object to iterate through (it CANNOT be a nullptr)
/// @param f the function object, to be invoked for each pointer.
///
/// The function signature should look like one of the following:
/// - `f(int i, const gr_float* p)`
/// - `f(int i, const gr_float*& p)`
/// - `f(int i, gr_float* p)`
template <class Fn>
inline void for_each_misc_GrFlt_ptr_(const grackle_field_data* fields, Fn f) {
  GR_INTERNAL_REQUIRE(fields != nullptr, "sanity check failed!");
#define ENTRY_NORMAL_UNEVOLVED(NAME) f(MiscLUT_GrFlt::NAME, fields->NAME);
#define ENTRY_OTHER(NAME) /* ... */
#define ENTRY(NAME, KIND) ENTRY_##KIND(NAME)
#include "field_data_misc_fdatamembers.def"
#undef ENTRY_NORMAL_UNEVOLVED
#undef ENTRY_OTHER
#undef ENTRY
}

enum struct AccessMode { Const, Mutable };

}  // namespace fadapt_detail

/// @brief Provides access to miscellaneous externally specified field data
///        that are NOT dynamically evolved by grackle.
///
/// Objects of this type are used to provide access to externally provided
/// individual field data pointers and @ref Multi1DView for externally provided
/// arrays of pointers. This is indended to be used in tandem with the
/// @ref SpeciesMultiView type (they provide access to unique subsets of all
/// field data).
///
/// You should prefer to use the explicitly type-aliases
/// @ref RdOnlyMiscFieldAdaptor and @ref MutableMiscFieldAdaptor
///
/// Just like  @ref SpeciesMultiView, object of this type are typically
/// associated with an @ref IndexRange object:
/// - for pointers accessed through this adaptor: index `i` of the pointer
///   is corresponds to the spatial `i` index of the associated @ref IndexRange
/// - for @ref Multi1DView objects accessed through this adaptor:
///   - The first axis (i.e. the contiguous, fast axis), corresponds to the
///     spatial `i` index of the associated @ref IndexRange
///   - The second axis (i.e. the slow axis) has an index for each field
///     specified in the associated array of pointers
/// In grackle configurations that handling multidimensional grids, the index
/// offset for the other spatial axes (i.e. the j-axis and k-axis) should
/// already be baked into pointers and @ref Multi1DView objects accessed through
/// this type.
///
/// Access Mode
/// -----------
///
/// @tparam Mode This template parameter dictates whether objects of this type
///      provide mutable or immutable access to the wrapped field data.
///
/// For more details see the docstrings for @ref RdOnlyMiscFieldAdaptor and
/// @ref MutableMiscFieldAdaptor
///
/// Motivation
/// ----------
/// The main motivations for introducing this type are to:
/// - "bake" spatial 2D/3D offsets of the associated @ref IndexRange into field
///   access
/// - to move away from passing passing a pair of arguments of types
///   `grackle_field_data*` and `SpeciesMultiView`. That practice can be a
///   little confusing to species density data could theoretically be
///   accessed through either argument (there's no ambiguity if the types are
///   `MiscFieldAdaptor` and `SpeciesMultiView`).
/// - eliminate remaining internal usage of @ref grackle_field_data (this will
///   simplify our newton raphson solver)
template <fadapt_detail::AccessMode Mode>
class MiscFieldAdaptor {
  // a lot of this class template's design was influenced by the anticipated
  // change that grackle_field_data start supplying at least one field with an
  // integer dtype

  // a useful compile-time constant
  static constexpr bool IsConst_ = (Mode == fadapt_detail::AccessMode::Const);

  // this is needed to call a private constructor
  friend class FieldAdaptorManager;

  // this is necessary to support implicit conversion from AccessMode::Mutable
  // to AccessMode::Const
  template <fadapt_detail::AccessMode M>
  friend class MiscFieldAdaptor;

public:
  // declare some useful public typedefs
  using Multi1DGrFltView =
      std::conditional_t<IsConst_, Multi1DView<const gr_float>,
                         Multi1DView<gr_float>>;
  using GrFlt_Ptr_type =
      std::conditional_t<IsConst_, const gr_float*, gr_float*>;

private:
  /// wraps the field slots tracked by
  /// @ref grackle_field_data::inject_pathway_metal_density
  Multi1DGrFltView inject_pathway_metal_density_;
  /// wraps the field slots tracked by
  /// @ref grackle_field_data::radiative_rxn_rates
  Multi1DGrFltView radiative_rxn_rates_;

  /// wraps miscellaneous field slots, internally indexed by
  /// @ref fadapt_detail::MiscLUT_GrFlt
  Multi1DGrFltView misc_fields_;

  /// @brief Primary Constructor
  ///
  /// This is the only way to build a fresh object of this type. At the moment,
  /// this is only allowed to be called by @ref FieldAdaptorManager
  MiscFieldAdaptor(Multi1DView<gr_float> inject_pathway_metal_density,
                   Multi1DView<gr_float> radiative_rxn_rates,
                   Multi1DView<gr_float> misc_fields)
      : inject_pathway_metal_density_(inject_pathway_metal_density),
        radiative_rxn_rates_(radiative_rxn_rates),
        misc_fields_(misc_fields) {
    // if we don't do this, the linter will complain when accessing the members
    // of this member that it is theoretically possible for us to be
    // dereferencing a nullptr
    GR_INTERNAL_REQUIRE(bool(misc_fields_), "sanity check failed");
  }

public:
  MiscFieldAdaptor() = default;
  MiscFieldAdaptor(const MiscFieldAdaptor& other) = default;
  MiscFieldAdaptor(MiscFieldAdaptor&& other) = default;
  MiscFieldAdaptor& operator=(const MiscFieldAdaptor& other) = default;
  MiscFieldAdaptor& operator=(MiscFieldAdaptor&& other) = default;

  // NOLINTBEGIN(google-explicit-constructor)
  // -> this lint is disabled because we explicitly want this constructor to
  //    support an implicit cast

  /// conversion constructor that facilitates implicit casts from an adaptor
  /// providing mutable data access values to an adaptor providing read-only
  /// data-access
  ///
  /// @note
  /// This is only defined Mode == fadapt_detail::AccessMode::Const. If it were
  /// defined in other cases, then it would duplicate the copy-constructor.
  MiscFieldAdaptor(
      const MiscFieldAdaptor<fadapt_detail::AccessMode::Mutable>& other)
    requires(Mode == fadapt_detail::AccessMode::Const)
      : inject_pathway_metal_density_(other.inject_pathway_metal_density_),
        radiative_rxn_rates_(other.radiative_rxn_rates_),
        misc_fields_(other.misc_fields_) {}

  // NOLINTEND(google-explicit-constructor)

  const Multi1DGrFltView& inject_pathway_metal_density() const {
    return inject_pathway_metal_density_;
  }

  const Multi1DGrFltView& radiative_rxn_rates() const {
    return radiative_rxn_rates_;
  }

#define GRIMPL_DEFINE_ACCESS_METHOD(NAME)                                      \
  GrFlt_Ptr_type NAME() const {                                                \
    return misc_fields_.contig1d_ptr(fadapt_detail::MiscLUT_GrFlt::NAME);      \
  }

  GRIMPL_DEFINE_ACCESS_METHOD(density)
  GRIMPL_DEFINE_ACCESS_METHOD(metal_density)
  GRIMPL_DEFINE_ACCESS_METHOD(dust_density)
  GRIMPL_DEFINE_ACCESS_METHOD(volumetric_heating_rate)
  GRIMPL_DEFINE_ACCESS_METHOD(specific_heating_rate)
  GRIMPL_DEFINE_ACCESS_METHOD(RT_heating_rate)
  GRIMPL_DEFINE_ACCESS_METHOD(H2_self_shielding_length)
  GRIMPL_DEFINE_ACCESS_METHOD(isrf_habing)

#undef GRIMPL_DEFINE_ACCESS_METHOD
};

/// @brief Provides read-only access to unevolved externally specified field
///     data.
///
/// Objects of this type should be treated as if they have the following
/// interface:
///
/// @code{.cpp}
/// class RdOnlyMiscFieldAdaptor {
///
///   const Multi1DView<const gr_float>& inject_pathway_metal_density() const;
///   const Multi1DView<const gr_float>& external_rad_rxn_rate() const;
///
///   const gr_float* density() const;
///   const gr_float* metal_density() const;
///   const gr_float* dust_density() const;
///   const gr_float* volumetric_heating_rate() const;
///   // ...
/// };
/// @endcode
///
/// @note
/// A @ref MutableMiscFieldAdaptor object can be implicitly converted to an
/// object of this type.
using RdOnlyMiscFieldAdaptor =
    MiscFieldAdaptor<fadapt_detail::AccessMode::Const>;

/// @brief Provides mutable access to unevolved externally specified field
///     data.
///
/// Objects of this type should be treated as if they have the following
/// interface:
///
/// @code{.cpp}
/// class MutableMiscFieldAdaptor {
///
///   const Multi1DView<gr_float>& inject_pathway_metal_density() const;
///   const Multi1DView<gr_float>& external_rad_rxn_rate() const;
///
///   gr_float* density() const;
///   gr_float* metal_density() const;
///   gr_float* dust_density() const;
///   gr_float* volumetric_heating_rate() const;
///   // ...
/// };
/// @endcode
using MutableMiscFieldAdaptor =
    MiscFieldAdaptor<fadapt_detail::AccessMode::Mutable>;

/// @brief This manages logic (and data) associated with adapting the
///        information within @ref grackle_field_data to a more convenient
///        format
///
/// Right now, a @ref FieldAdaptorManager instance is constructed so that it
/// tracks a pointer to a @ref grackle_field_data pointer. For the duration of
/// the instance's lifetime, that pointer must remain valid and none of its
/// data should be directly mutated (other than values within the pointers of
/// dynamically evolved fields). For that reason, instances of this type can't
/// persist between Grackle API calls (i.e. if we create an instance during an
/// API call, we destroy the instance after completing the associated work).
///
/// The impetus for creating this type was to have a single place where we
/// could stick the memory management associated with and the logic for
/// creating a @ref SpeciesMultiView.
///
/// The role of this type will probably evolve with time. For example, one
/// could imagine creating a @ref Multi1DView dedicated to tracking RT fields
/// or perhaps a @ref Multi1DView dedicated to any/all non-dynamically evolved
/// fields. In the future, (e.g. in a 4.0 release) we might restructure the
/// internals of @ref grackle_field_data and this type may need to do less work
class FieldAdaptorManager {
  // the field_data that is wrapped
  const grackle_field_data* field_data_;

  // we'll probably need to tailor the precise memory management strategies to
  // the backend, so we'll start out simple
  std::vector<gr_float*> sp_arr_of_ptrs_;

  // tracks intervals of indices corresponding to different kinds of species
  PartMap<SpKind> sp_kind_map_;

  // tracks number of radiative reaction rates and injection pathways
  int n_radiative_rxn_rates_, n_inject_pathways_;

  // tracks field ptrs with counterparts in @ref fadapt_detail::MiscLUT_GrFlt
  std::vector<gr_float*> misc_arr_of_ptrs_grflt_;

public:
  /// Override the wrapped @ref grackle_field_data pointer (and associated
  /// @ref chemistry_data_storage pointer).
  ///
  /// This is pretty dangerous to use:
  /// - challenging, difficult-to-understand bugs will arise if you try to
  ///   access a @ref SpeciesMultiView that was created before you called this
  ///   method.
  /// - this **ONLY** exists as an optimization for the case where you would
  ///   overwrite one instance with a new instance (i.e. it lets avoid a heap
  ///   allocation). We should remove this (or make it private) when we stop
  ///   tracking an instance within @ref time_deriv_0d::ContextPack.
  ///
  /// @note
  /// If we remove the default constructor, we'll have the option to drop the
  /// @p sp_kind_map argument (and assume that value specified during
  /// construction doesn't change during this operation)
  void unsafe_reset_wrapped_ptr(const grackle_field_data& field_data,
                                const chemistry_data_storage& my_rates);

  /// @brief Construct a new instance
  FieldAdaptorManager(const grackle_field_data& field_data,
                      const chemistry_data_storage& my_rates)
      : field_data_(nullptr) {
    unsafe_reset_wrapped_ptr(field_data, my_rates);
  }

  FieldAdaptorManager() = default;  // this exists to support move-operations
  FieldAdaptorManager(FieldAdaptorManager&&) = default;
  FieldAdaptorManager& operator=(FieldAdaptorManager&&) = default;

  // use of copy-constructor or copy-assignment is probably out of error
  // (we can always define them later)
  FieldAdaptorManager(const FieldAdaptorManager&) = delete;
  FieldAdaptorManager& operator=(const FieldAdaptorManager&) = delete;

  /// @brief retrieve views of the dynamically evolved species data
  SpeciesMultiView<gr_float> get_species_data(IndexRange idx_range) const {
    int i_extent = field_data_->grid_dimension[0];
    SpeciesMultiView<gr_float> out(sp_arr_of_ptrs_.data(), i_extent,
                                   sp_arr_of_ptrs_.size());

    // we intentionally use i = 0 so that we properly support loops from
    // idx_range.i_start to idx_range.i_stop
    int ptr_offset = layoutleft_3D_index_to_1D_(field_data_->grid_dimension, 0,
                                                idx_range.j, idx_range.k);
    out.override_ptr_offset_and_ilen(ptr_offset, i_extent);
    return out;
  }

  /// @brief retrieve pointer of the externally specified specific internal
  ///     energy field data
  gr_float* get_internal_energy(IndexRange idx_range) const {
    // we intentionally use i = 0 so that we properly support loops from
    // idx_range.i_start to idx_range.i_stop
    int ptr_offset = layoutleft_3D_index_to_1D_(field_data_->grid_dimension, 0,
                                                idx_range.j, idx_range.k);
    return field_data_->internal_energy + ptr_offset;
  }

  /// @brief retrieve views of the miscellaneous unevolved field data
  MutableMiscFieldAdaptor get_misc_field_data(IndexRange idx_range) const {
    int i_extent = field_data_->grid_dimension[0];
    // we intentionally use i = 0 so that we properly support loops from
    // idx_range.i_start to idx_range.i_stop
    int ptr_offset = layoutleft_3D_index_to_1D_(field_data_->grid_dimension, 0,
                                                idx_range.j, idx_range.k);

    auto mk_mview = [=](gr_float* const* ptr, int n) -> Multi1DView<gr_float> {
      if (n == 0) {
        return Multi1DView<gr_float>();
      }
      GR_INTERNAL_REQUIRE(ptr != nullptr, "sanity check failed");
      Multi1DView<gr_float> tmp(ptr, n, i_extent);
      tmp.override_ptr_offset_and_ilen(ptr_offset, i_extent);
      return tmp;
    };

    return MutableMiscFieldAdaptor(
        mk_mview(field_data_->inject_pathway_metal_density, n_inject_pathways_),
        mk_mview(field_data_->radiative_rxn_rates, n_radiative_rxn_rates_),
        mk_mview(misc_arr_of_ptrs_grflt_.data(),
                 misc_arr_of_ptrs_grflt_.size()));
  }
};

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // FIELD_ADAPTOR_HPP
