//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares the GeneralView construct
///
//===----------------------------------------------------------------------===//

#ifndef SUPPORT_VIEW_HPP
#define SUPPORT_VIEW_HPP

#include "support/config.hpp"
#include "support/shared_ptr.hpp"
#include "support/status_reporting.hpp"

#include <concepts>
#include <cstring>  // std::memcpy
#include <string>
#include <type_traits>  // std::remove_pointer_t, std::is_pointer_v

// A brief discussion on Views and Data Layout
// ===========================================
//
// Background
// ----------
// For some background, C++23 introduced `std::mdspan` to describe
// multi-dimensional views. A `std::mdspan` is parameterized by
// - the data's extents (aka the shape)
// - the data's layout, which dictates how a multidimensional index is mapped
//   to a 1D pointer offset
//
// For views of contiguous data there are 2 obvious layouts:
// 1. layout-right: where the stride is `1` along the rightmost extent.
//    - for extents `{a,b,c}`, an optimal nested for-loop will iterates from
//      `0` up to `a` in the outermost loop and from `0` up to `c`
//      in the innermost loop
//    - this is the "natural layout" for a multidimensional c-style array
//      `arr[a][b][c]`
// 2. layout-left: where the stride is `1` along the leftmost extent
//    - for extents `{a,b,c}`, an optimal nested for-loop will iterates from
//      `0` up to `c` in the outermost loop and from `0` up to `a`
//      in the innermost loop
//    - this is the "natural layout" for a multidimensional fortran array
//      `arr(a, b, c)`
//
// Views In Grackle
// ----------------
// Since Grackle doesn't yet use C++23, we define our own custom view type.
//
// Because Grackle was originally written in Fortran, all 3d arrays
// (they represent spatial grids have left layout). However, there are also
// some arrays with right layout (e.g. and gaussj after transcription and
// interpolation grids). It would nice to be as consistent as possible.
// Since Grackle is now written in C++, we will be using Right Layout
//
// The Plan
// --------
// We are starting to transition away from treating fields as full 3D spatial
// grids and moving towards treating them as 1D spatial grids. While we do
// this, this is a natural place for us to start transitioning the standard
// layout type
//
// Once we finish transitioning the layout type, we should delete the
// `DataLayout` type and simplify GeneralView down to View
namespace GRIMPL_NAMESPACE_DECL {

/// @brief describes the data layout
///
/// For contiguous multidimensional view with:
/// - LEFT layout means that the leftmost component of a multidimensional index
///   is the contiguous axis. This corresponds the "natural" layout of Fortran
///   arrays
/// - RIGHT layout means that the rightmost component of a multidimensional
///   index is the contiguous axis. This corresponds the "natural" layout of
///   arrays in C/C++
enum struct DataLayout {
  LEFT,  ///< the leftmost dimension has a stride 1
  RIGHT  ///< the rightmost dimension has a stride 1
};

namespace view_detail {

// define template and some partial specializations to implement MkPtr_t
template <typename value_type, int Rank>
struct MkPtr_ {
  static_assert(0 < Rank && Rank < 4, "rank isn't 1, 2 or 3");
  using type = value_type*;
};

template <typename value_type>
struct MkPtr_<value_type, 2> {
  using type = value_type**;
};

template <typename value_type>
struct MkPtr_<value_type, 3> {
  using type = value_type***;
};

/// machinery that provides the appropriate pointer to ``value_type``
///
/// Examples: ``MkPtr_t<double, 3>::type`` is ``double***``
///           ``MkPtr_t<const int, 2>::type`` is ``const int**``
///           ``MkPtr_t<const int, 1>::type`` is ``const int*``
template <typename value_type, int Rank>
using MkPtr_t = typename MkPtr_<value_type, Rank>::type;

/// this simply helps us implement the GeneralView class template
template <typename T>
struct MDPtrProps_ {
  // try to strip off 3-pointer layers (it's ok to have fewer layers)
  using strip0_ = std::remove_pointer_t<T>;
  using strip1_ = std::remove_pointer_t<strip0_>;
  using type = std::remove_pointer_t<strip1_>;

  static constexpr int rank =
      (1 + int(std::is_pointer_v<strip0_>) + int(std::is_pointer_v<strip1_>) +
       int(std::is_pointer_v<type>));

  static_assert(0 < rank && rank < 4, "template arg must be 1D, 2D, or 3D");
};

struct UnmanagedDeleter {
  template <class T>
  void operator()(T* ptr) { /* no-op*/ }
};

}  // namespace view_detail

/// A general purpose multidimensional view
///
/// @tparam T defines the datatype and dimensionality of the span. This is
///     easiest to explain with examples.
///       - ``float**`` specifies a 2D GeneralView of ``float`` values
///       - ``const double***`` specifies a 3D GeneralView of ``const double``
///         values
///     Be aware that the use of multiple of multiple pointer indirection is
///     purely a symbolic shorthand. Under the hood, ``int*`` is used whether
///     this parameter is ``int*``, ``int**``, or ``int***``.
///
/// Overview
/// --------
/// You should think of instances of the class template as a special kind of
/// pointer:
///  - instances can be empty (i.e. they encode a nullptr) or store the address
///    to memory that is used to store a multidimensional array
///  - instances also track the shape of the multidimensional array in order
///    to support. For example, an to access the value stored at index
///    ``i``, ``j``, ``k`` in data represented by an instance ``view`` using
///    ``view(i,j,k)`` where ``i`` is the index along the fast access (we could
///    add support for customizing data layout in the future if we deem it
///    useful)
///  - it has pointer semantics (more on this below)
///
/// This class template operates in 2 modes:
/// 1. Unmanaged mode where it just wraps an externally managed pointer. In
///    this case, the View's creator is repsonsible for making sure that the
///    wrapped pointer lives for as long as the associated View.
/// 2. Managed mode where the View behaves a lot like shared pointer
///
/// The idea of a ``GeneralView`` is common in various C++ HPC libraries (e.g.
/// see Kokkos or Raja). Enzo-E makes use of a similar ``CelloGeneralView``. In
/// modern C++ lingo this is a kind of span. If we were using C++23, we might
/// use std::mdspan instead of defining a custom type. The interface is
/// designed so that we can easily transition to wrapping a Kokkos View.
///
/// Motivation
/// ----------
/// This class template primarily exists to ease the process of transcribing
/// fortran logic multidimensional arrays.
///
/// More detailed description
/// -------------------------
/// It is important to understand that this has all of the semantics of a
/// pointer and not the "value semantics" of a container implemented by
/// C++'s standard library.
///
/// Let's consider a few key scenarios:
/// 1. Const-semantics:
///    - When you have a GeneralView of ``const`` values,
///      ``GeneralView<const int*>``, you can't modify the values, similar to
///      ``const int*``. There is no container equivalent (e.g.
///      ``std::vector<const int>`` doesn't exist)
///    - Like a variable holding a ``const`` pointer to an integer,
///      ``int const *``, a variable holding a ``const GeneralView<int*>`` can
///      be used to freely modify referenced values. In both cases ``const``
///      means that the properties of the array (shape/memory-address) can't
///      change. (In contrast, you can't mutate elements of a
///      ``const std::vector<int>``)
/// 2. Copying/assignment:
///    - Like with copying a pointer, copying a GeneralView just copies the
///      properites of the underlying data (shape/memory-address). If you store
///      a copy of ``view_a`` and store it in a variable ``view_b``, then
///      ``view_a`` and ``view_b`` can be used to access/modify data at the same
///      memory location. If ``view_b`` previously held information about a
///      different view, the act of copying has no impact on the values in the
///      old view. (Both behaviors contrast with ``std::vector`` where copy
///      operations
///      always involve making a deepcopy).
///
/// Owning data and Device Memory
/// -----------------------------
/// When an object owns data, it behaves exactly like a shared pointer. In fact
/// the type is currently composed out of @ref SharedPtr and implements the
/// vast majority of its semantics.
///
/// The View is compatible with device memory in the same way that a
/// @ref SharedPtr is compatible with device memory. See the docstring of
/// @ref SharedPtr for more details. The constraints enforced by the top-level
/// `requires` clause are intended to help support device memory in the future
///
/// Considerations
/// --------------
/// In the long-term, it may make sense to use a ``GeneralView`` template class
/// that wraps Kokkos::View. It is a relatively elegant way to attach
/// information about where memory is allocated. I think a Kokkos View tracks
/// memory in a slightly more centralized way (and associates names with
/// allocations to facillitate better performance analysis)
///
/// We may want to remove all use of the 3D GeneralView.
template <typename T, DataLayout data_layout>
  requires(std::is_trivially_default_constructible_v<T> &&
           std::is_trivially_copy_constructible_v<T> &&
           std::is_trivially_copy_assignable_v<T>)
class GeneralView {
  // first, we define useful types used by instances of the class template
  using ptrprops_ = view_detail::MDPtrProps_<T>;

public:
  /// the element type
  using element_type = typename ptrprops_::type;
  using reference_type = element_type&;
  using size_type = int;  // maybe revisit this?
  static constexpr int rank = ptrprops_::rank;
  static constexpr DataLayout layout = data_layout;

private:
  // these entries exist to help us support implicit casts of views of mutable
  // data to the corresponding view of const data
  using non_const_ptr_ =
      view_detail::MkPtr_t<std::remove_const_t<element_type>, rank>;
  using const_ptr_ = view_detail::MkPtr_t<std::add_const_t<element_type>, rank>;
  friend class GeneralView<const_ptr_, data_layout>;

  // this helps avoid some tricky situations with constructors
  static_assert(!std::is_same_v<element_type, char> &&
                !std::is_same_v<element_type, const char>);

  // attributes:
  SharedPtr<element_type> data_;
  size_type extent_[rank];
  size_type strides_[rank];

private:  // helper methods
  void check_invariants_() const {
    if (bool(data_) && extent_[0] <= 0) {
      GRIMPL_ERROR("ilen can't be 0 for non nullptr");
    }
    for (int i = 0; i < rank; i++) {
      GRIMPL_REQUIRE(extent_[i] >= 0, "extent can't be negative");
    }
  }

  // this is called by an allocating constructor. All members other than data_
  // should already be set up
  void allocate_mem_() {
    size_type size = 1;
    for (int i = 0; i < rank; i++) {
      size *= extent_[i];
      GRIMPL_REQUIRE(extent_[i] >= 0, "extent can't be negative");
    }
    using cur_element_type = std::remove_cv_t<element_type>;
    cur_element_type* ptr = new element_type[size];
    for (int i = 0; i < size; i++) {
      ptr[i] = cur_element_type{0};
    }

    data_ = SharedPtr<element_type>(ptr, [](element_type* p) { delete[] p; });
  }

public:
  /// Default constructor
  ///
  /// @note
  /// The syntax ensures that the contents of extent_ are all initialized to
  /// zero since extent_ is an array of non-class types
  GeneralView() : data_{}, extent_{}, strides_{} {}

  ///@{
  /// Construct a view from an existing pointer `ptr`. Every arg after the
  /// pointer specifies the extent of an axis
  GeneralView(element_type* ptr, int ilen)
    requires(rank == 1)
      : data_(ptr, view_detail::UnmanagedDeleter{}),
        extent_{ilen},
        strides_{1} {
    check_invariants_();
  }

  GeneralView(element_type* ptr, int ilen, int jlen)
    requires(rank == 2)
      : data_(ptr, view_detail::UnmanagedDeleter{}), extent_{ilen, jlen} {
    if constexpr (layout == DataLayout::LEFT) {
      strides_[0] = 1;
      strides_[1] = ilen;
    } else {
      strides_[0] = jlen;
      strides_[1] = 1;
    }
    check_invariants_();
  }

  GeneralView(element_type* ptr, int ilen, int jlen, int klen)
    requires(rank == 3)
      : data_(ptr, view_detail::UnmanagedDeleter{}), extent_{ilen, jlen, klen} {
    if constexpr (layout == DataLayout::LEFT) {
      strides_[0] = 1;
      strides_[1] = ilen;
      strides_[2] = ilen * jlen;
    } else {
      strides_[0] = jlen * klen;
      strides_[1] = klen;
      strides_[2] = 1;
    }
    check_invariants_();
  }
  ///@}

  ///@{
  /// @brief allocating constructor
  ///
  /// Constructs an object that manages its own memory.
  ///
  /// The first argument is a label to be associated with the allocation.
  /// Currently, this isn't used for anything, but it is here for compatibility
  /// with compatibility with `Kokkos::View`'s constructor. It will be used to
  /// support profiling & debugging in the future when/if we start supporting
  /// Kokkos.
  ///
  /// Every arg after the extent of an axis.
  GeneralView(const std::string& label, int ilen)
    requires(rank == 1)
      : data_(), extent_{ilen}, strides_{1} {
    allocate_mem_();
  }

  GeneralView(const std::string& label, int ilen, int jlen)
    requires(rank == 2)
      : data_(), extent_{ilen, jlen} {
    if constexpr (layout == DataLayout::LEFT) {
      strides_[0] = 1;
      strides_[1] = ilen;
    } else {
      strides_[0] = jlen;
      strides_[1] = 1;
    }
    allocate_mem_();
  }

  GeneralView(const std::string& label, int ilen, int jlen, int klen)
    requires(rank == 3)
      : data_(), extent_{ilen, jlen, klen} {
    if constexpr (layout == DataLayout::LEFT) {
      strides_[0] = 1;
      strides_[1] = ilen;
      strides_[2] = ilen * jlen;
    } else {
      strides_[0] = jlen * klen;
      strides_[1] = klen;
      strides_[2] = 1;
    }
    allocate_mem_();
  }
  ///@}

  /// conversion constructor that facilitates implicit casts from views of
  /// non-constant values to views of constant values
  ///
  /// For example, this allows implicit creation of ``GeneralView<const
  /// double**>`` from ``GeneralView<double**>``
  ///
  /// @note
  /// This is only defined for instances of GeneralView for which T is a pointer
  /// to a a const (e.g. `const int*`, `const double**`). If it were defined
  /// when T is not a pointer-to-const, then it would duplicate the
  /// copy-constructor.
  // NOLINTNEXTLINE(google-explicit-constructor)
  GeneralView(const GeneralView<non_const_ptr_, layout>& other)
    requires(std::same_as<T, const_ptr_>)
  {
    element_type* ptr = const_cast<element_type*>(other.data_.get());
    // we use shared_ptr's aliasing constructor right here to facillitate the
    // const_cast
    data_ = SharedPtr<element_type>(other.data_, ptr);
    for (int i = 0; i < rank; i++) {
      extent_[i] = other.extent_[i];
      strides_[i] = other.strides_[i];
    }
  }

  // explicitly use defaults for a handful of cases
  ~GeneralView() = default;
  GeneralView(const GeneralView&) = default;             // copy constructor
  GeneralView(GeneralView&&) = default;                  // move constructor
  GeneralView& operator=(const GeneralView&) = default;  // copy assignment
  GeneralView& operator=(GeneralView&&) = default;       // move assignment

  /// returns whether `*this` has associated data (it doesn't wrap a nullptr)
  explicit operator bool() const noexcept { return bool(data_); }

  element_type* data() const noexcept { return data_.get(); }
  size_type extent(int i) const {
    GRIMPL_REQUIRE(i >= 0 && i <= rank,
                   "i must be non-negative and can't exceed %d", rank - 1);
    return extent_[i];
  }
  size_type stride(int i) const {
    GRIMPL_REQUIRE(i >= 0 && i <= rank,
                   "i must be non-negative and can't exceed %d", rank - 1);
    return strides_[i];
  }

  ///@{
  /// Implements multi-dimensional indexing. The first argument corresponds
  /// to the contiguous axis
  GRIMPL_FORCE_INLINE element_type& operator()(int i) const {
    static_assert(rank == 1, "1 index should only be specified for 1D views");
    return data_[i];  // strides_[0] == 1
  }

  GRIMPL_FORCE_INLINE element_type& operator()(int i, int j) const {
    static_assert(rank == 2, "2 indices should only be specified for 2D views");
    if constexpr (layout == DataLayout::LEFT) {
      return data_[i + j * strides_[1]];  // strides_[0] == 1
    } else {
      return data_[i * strides_[0] + j];  // strides_[1] == 1
    }
  }

  GRIMPL_FORCE_INLINE element_type& operator()(int i, int j, int k) const {
    static_assert(rank == 3, "3 indices should only be specified for 3D views");
    if constexpr (layout == DataLayout::LEFT) {
      return data_[i + j * strides_[1] + k * strides_[2]];  // strides_[0] == 1
    } else {
      return data_[i * strides_[0] + j * strides_[1] + k];  // strides_[2] == 1
    }
  }
  ///@}

  /// Return the pointer to the start of the ``i``th contiguous 1d span.
  ///
  /// This method exists purely to provide feature parity with @ref Multi1DView.
  /// This is useful if you want to change the underlying type of the data
  /// that is being passed to a function. For that reason, this method only
  /// supports view with a rank of 2.
  ///
  /// Performance
  /// -----------
  /// Using "normal" multidimensional indexing (i.e. not this method) to access
  /// elements generally produces instructions with comparable or better
  /// performance than using this method. This directly constrasts the advise
  /// given for the methods of @ref Multi1DView.
  GRIMPL_FORCE_INLINE element_type* contig1d_ptr(int i) const {
    static_assert(rank == 2, "This method is only provided for 2D views");
    static_assert(layout == DataLayout::RIGHT,
                  "This method currently requires a right data layout");
    return data_.get() + (i * strides_[0]);
  }
};

/// a placeholder for Kokkos::deep_copy
///
/// The premise is that this function copies data from src to dest. In the
/// future, this should support the case where src and dest are defined in
/// different memory spaces. For now, we'll keep the implementation simple
///
/// @note
/// Right now, we loudly fail if @p dest and @p src are incompatible. In the
/// future, this may become undefined behavior for performance reasons
template <class ViewDest, class ViewSrc>
void deep_copy(const ViewDest& dest, const ViewSrc& src) {
  // there's a lot of room here to maximize performance... I think the best
  // case scenario is to use Kokkos's implementation, rather than do this
  // ourselves
  using DestValueType = std::remove_cv_t<typename ViewDest::element_type>;
  using SrcValueType = std::remove_cv_t<typename ViewSrc::element_type>;
  static_assert(std::is_same_v<SrcValueType, DestValueType>);
  static_assert(ViewDest::rank == ViewSrc::rank);

  int total_size = 1;
  for (int i = 0; i < ViewDest::rank; i++) {
    total_size *= src.extent(i);
    if (src.stride(i) != dest.stride(i)) {
      GR_INTERNAL_ERROR("only supports views with equivalent strides");
    } else if (src.extent(i) != dest.extent(i)) {
      GR_INTERNAL_ERROR("only supports views with equivalent extents");
    }
  }

  bool is_layout_right, is_contig;
  if constexpr (ViewSrc::rank == 1) {
    is_contig = src.stride(0) == 1;
    is_layout_right = true;
  } else {
    is_layout_right = src.stride(0) > src.stride(ViewSrc::rank - 1);
    is_contig = true;
    if (is_layout_right) {
      is_contig = src.stride(ViewSrc::rank - 1) == 1;
      for (int i = 0; i < (ViewSrc::rank - 1); i++) {
        is_contig = is_contig &&
                    (src.stride(i) == (src.extent(i + 1) * src.stride(i + 1)));
      }
    } else {
      is_contig = src.stride(0) == 1;
      for (int i = 1; i < ViewSrc::rank; i++) {
        is_contig = is_contig &&
                    (src.stride(i) == (src.extent(i - 1) * src.stride(i - 1)));
      }
    }
  }

  if (is_contig) {
    std::memcpy(dest.data(), src.data(),
                static_cast<std::size_t>(total_size) * sizeof(SrcValueType));
  } else {
    // this shouldn't currently be possible...
    GR_INTERNAL_ERROR("This shouldn't be possible");
    // to support this, we would need to write some for-loops
  }
}

/// @brief a multidimensional view with a data layout equivalent to fortran
///
/// REMINDER: we use 0-indexing
template <typename T>
using FortranView = GeneralView<T, DataLayout::LEFT>;

/// @brief a multidimensional view with C++'s "natural" data layout
template <typename T>
using View = GeneralView<T, DataLayout::RIGHT>;

/// @brief Represents a sequence of pointers.
///
/// At this time, instances never own the underlying memory (those allocations
/// are managed outside of this type). The primary feature of this type is that
/// it implements the interface of a `View<T**>`. If you have an instance
/// called `mview`, then you can invoke `mview(i,j)` to access an element.
///
/// - (Just like for `View<T**>`) in the expression `mview(i,j)`:
///   - `i` specifies the index along the non-contiguous axis
///   - `j` specifies the index along the contiguous axis
/// - in practice, you may want to avoid using `mview(i,j)` within a tight
///   loop for the aliasing-related reasons discussed down below. With that
///   said, this interface is quite useuf in certain contexts
/// - the initial impetus for providing this interface will be for setting up
///   the vector used in the Newton-Rapshon solver
///
/// Data Layout Considerations
/// ==========================
/// While it may be obvious, it's worth emphasizing that under this type
/// effectively remaps the "natural data layout" of an array of pointers in
/// C/C++ in order to be consistent with the data layout of `View<T**>`.
///
/// Let's elaborate and consider a variable ``a`` that represents a 2D matrix
/// with shape ``(m,n)``. It's useful to recall that the mathematical notation
/// for specifying a matrix element is ``aᵢⱼ`` (where ``i`` increases as you go
/// down a column and ``j`` increases as you move along a row).
///
/// Suppose ``a`` is represented by a type ``T**``:
/// - To access an element, you would write an ``a[i][j]``.
/// - Because this expression is equivalent to ``(a[i])[j]``, it's easy to see
///   that incrementing the ``j`` index points to an adjacent memory location.
/// - This has row-major ordering or right-layout (i.e. data is contiguous
///   along the rightmost extent).
///
/// Now, instead suppose ``a`` is represented by ``Multi1DView<T>``:
/// - To access an element, you would write ``a(i,j)``.
/// - The type is designed such that incrementing the ``i`` index will point
///   to an adjacent memory location.
/// - This has column-major ordering or left-layout (i.e. data is contiguous
///   along the leftmost extent)
///
/// All of this is to say that you should think of individual 1d views in this
/// type as if they are filling different columns of data.
///
/// @note
/// If we were willing to make View<T**> use the natural right-layout,
///
/// Array of Pointers vs Pointer of Pointers
/// ========================================
/// An important implementation question is whether we should declare this
/// type's `data_` member as a fixed size c-style array of pointers or a
/// pointer to pointers
///
/// 1. a fixed size c-style array of pointers.
///    - the declaration of the `data_` data-member would look like
///      `T* data_[BIG_NUM]`, where `BIG_NUM` is a compile-time constant (we
///      *could* instead make it a template-parameter of the type)
///    - currently, ``BIG_NUM`` needs to be ~50 to be able to track pointers for
///      all known species densities
///    - in this case, the `data_` data-member would take up approximately
///      ``BIG_NUM * sizeof(void*)`` bytes (the amount of memory associated
///      with each stored pointer is irrelevant to this discussion)
/// 2. OR a pointer of pointers
///    - the declaration of the `data_` data-member would look like `T** data_`
///    - in this case, the `data_` data-member would take up approximately
///      ``sizeof(void*)`` bytes (the amount of memory associated
///      with each stored pointer is irrelevant to this discussion)
///
/// The main tradeoff:
/// - For a stack-allocated ``Multi1DView<T>`` instance called ``mview``,
///   accessing a value with ``mview(i, j)`` under the first approach involves
///   1 fewer pointer dereferences
/// - the size of the ``data_`` member is significantly larger for the first
///   approach. Thus, a stack-allocated ``Multi1DView`` instance requires much
///   more stack-space. This *might* be important on GPUs (per-thread stack
///   usage can limit the number of usable GPU threads). This may encourage
///   passing views around by reference (which effectively adds another pointer
///   dereference).
///
/// The big question pertains to a for-loop when we we call `mview(i,j)`. We
/// have taken steps to ensure that the underlying `data_[j][idx]` access is
/// always inlined. Generally, a C/C++ compiler would insert extra instructions
/// to check whether `data_[j]` is changes between accesses. I suspect, that
/// first approach may make it easier to conclude at compile time that the
/// value won't change (but I don't actually know -- it almost certainly
/// depends on whether there are other function calls inside the loop and what
/// assumptions the compiler can make about them).
///
/// We defer this point to the future since
/// 1. this construct will be at least as performant as the code it replaces
/// 2. If we really want to treat the data as 2D view in a tight loop, we
///    should really be copying the data into a contiguous array so we can
///    track it directly in a `View<T**>`
template <typename T>
class Multi1DView {
public:
  // define type-aliases consistent with View<T**>
  using element_type = T;
  using reference_type = element_type&;
  using size_type = int;
  static constexpr int rank = 2;
  static constexpr DataLayout layout = DataLayout::RIGHT;

private:
  using non_const_elem_type_ = typename std::remove_const_t<element_type>;
  using const_elem_type_ = typename std::add_const_t<element_type>;
  friend class Multi1DView<const_elem_type_>;

  // the choice to declare `data_` as `element_type*const*`, rather than
  // `element_type**` is intended to make sure that we never accidently mutate
  // a pointer address
  element_type* const* data_;
  /// number of pointers tracked by data_
  size_type n_ptr_;
  /// a constant offset applied to each pointer in data_
  size_type ptr_offset_;
  /// number of elements accessible through each pointer
  ///
  /// For a pointer in `data_` called `ptr`, a `Multi1DView` instance provides
  /// access to values at `ptr[ptr_offset_ + i]` for `0 <= i < elem_in_ptr_`.
  size_type elem_in_ptr_;

public:
  /// Default constructor
  ///
  /// @note
  /// The syntax ensures that the contents of extent_ are all initialized to
  /// zero since extent_ is an array of non-class types
  Multi1DView() : data_{nullptr}, n_ptr_{0}, ptr_offset_{0}, elem_in_ptr_{0} {}

  /// Construct an instance a from an array of pointers, @p arr_of_ptr. Every
  /// subsequent arg specifies the extent of an axis (from the slowest axis to
  /// the fastest axis)
  ///
  /// The provided @p arr_of_ptr should not be a nullptr or hold a nullptr.
  /// Furthermore, undefined behavior may arise if the constructed object
  /// outlives the memory associated associated with the argument (it is of
  /// course ok for the arg's memory to be freed before the object's destructor
  /// is called)
  Multi1DView(element_type* const* arr_of_ptr, int n_ptr, int elem_in_ptr)
      : data_(arr_of_ptr),
        n_ptr_{n_ptr},
        ptr_offset_{0},
        elem_in_ptr_{elem_in_ptr} {
    GRIMPL_REQUIRE(n_ptr > 0, "n_ptr must be positive");
    GRIMPL_REQUIRE(elem_in_ptr > 0, "elem_in_ptr must be positive");
    GRIMPL_REQUIRE(arr_of_ptr != nullptr, "arr_of_ptr is a nullptr");

    // we are not ready to enforce the following invariant yet (it will be a
    // useful safety check once we are ready)

    // for (int j = 0; j < jlen; j++) {
    //   GRIMPL_REQUIRE(arr_of_ptr[j] != nullptr, "arr_of_ptr holds nullptr");
    // }
  }

  // This is a quick and dirty solution. Ideally, we would set this in the
  // constructor (I'm just not clear on the best way to differentiate the
  // ptr_offset from the extents)
  void override_ptr_offset_and_ilen(int ptr_offset, int jlen) {
    GRIMPL_REQUIRE(ptr_offset >= 0, "ptr_offset can't be negative");
    GRIMPL_REQUIRE(jlen > 0, "jlen must be positive");
    ptr_offset_ = ptr_offset;
    elem_in_ptr_ = jlen;
  }

  /// conversion constructor that facilitates implicit casts from views of
  /// non-constant values to views of constant values
  ///
  /// For example, this allows implicit creation of ``View<const double**>``
  /// from ``View<double**>``
  ///
  /// @note
  /// This is only defined for instances of View for which T is const-qualified.
  /// If it were defined when
  /// T is not a pointer-to-const, then it would duplicate the copy-constructor.
  // NOLINTNEXTLINE(google-explicit-constructor)
  Multi1DView(const Multi1DView<non_const_elem_type_>& other)
    requires(std::same_as<T, const_elem_type_>)
      : data_{other.data_},
        n_ptr_{other.n_ptr_},
        ptr_offset_{other.ptr_offset_},
        elem_in_ptr_{other.elem_in_ptr_} {}

  // explicitly use defaults for a handful of cases
  ~Multi1DView() = default;
  Multi1DView(const Multi1DView&) = default;             // copy constructor
  Multi1DView(Multi1DView&&) = default;                  // move constructor
  Multi1DView& operator=(const Multi1DView&) = default;  // copy assignment
  Multi1DView& operator=(Multi1DView&&) = default;       // move assignment

  /// returns whether `*this` has associated data (it doesn't wrap a nullptr)
  explicit operator bool() const noexcept { return data_ != nullptr; }

  size_type extent(int i) const {
    switch (i) {
      case 0:
        return n_ptr_;
      case 1:
        return elem_in_ptr_;  // <- contiguous axis
      default:
        GRIMPL_ERROR("i must be 0 or 1");
    }
  }

  /// Access the element corresponding to the provided multidimensional index
  ///
  /// @note
  /// For consistency with the element-access method provided by View<T**>, the
  /// the second argument corresponds to the contiguous axis.
  GRIMPL_FORCE_INLINE element_type& operator()(int i, int j) const {
    return data_[i][j + ptr_offset_];
  }

  /// Return the pointer to the start of the ``i``th contiguous 1d span
  ///
  /// @note
  /// Ideally, this method wouldn't exist since it's a departure from the
  /// basic interface of a 2d array (i.e. its a leaky abstraction). But, for
  /// performance purposes, it's a necessary evil
  ///
  /// Purpose
  /// -------
  /// This method serves as an alternative mechanism for accessing values when
  /// iterating over a multiview, as opposed to direct multidimensional
  /// indexing.
  ///
  /// Consider the following code snippets how you might loop over 2 contiguous
  /// slices at `idxA` and `idxB` from an instance called `mview`. For the sake
  /// of this discussion, we use `OP` to denote the operations using these
  /// values (it could represent a function call or multiple operations directly
  /// inscribed into the loop that may or may not involve function calls).
  /// Suppose we store the results in an output buffer, `buf`.
  ///
  /// Using normal multidimensional-array access:
  /// @code{cpp}
  /// for (int i = i_start; i < i_stop; i++) {
  ///   buf[i] = OP(mview(idxA, i), mview(idxB, i) /* , <other args...> */);
  /// }
  /// @endcode
  ///
  /// Using this method:
  /// @code{cpp}
  /// double* ptr_A = mview.contig1d_ptr(idxA);
  /// double* ptr_B = mview.contig1d_ptr(idxB);
  /// for (int i = i_start; i < i_stop; i++) {
  ///   buf[i] = OP(ptr_A[i], ptr_B[i] /* , <other args...> */);
  /// }
  /// @endcode
  ///
  /// The second approach will generally compile to instructions with
  /// perfomance that is comparable or superior to the former.
  /// - This is fundamentally a consequence of the fact that each occurence of
  ///   `mview(idxA,i)` corresponds to 2 levels of pointer-dereferences. In the
  ///   second approach, we are manually caching one-level of dereferences
  /// - While a compiler *may* be able to automatically cache one level of the
  ///   pointer dereferences, but that depends on the precise details of the
  ///   operations performed in the loop. For example, the presence of a
  ///   non-inlined function-call may prevent such an optimization.
  GRIMPL_FORCE_INLINE element_type* contig1d_ptr(int i) const {
    // I don't love the name of this method (I'm open to alternatives).
    // Relevant requirements:
    // -> we want to be able to add it to the View<T**> method.
    // -> while we could call it something like get_column, I think referring to
    //    rows/columns may be confusing since this type remaps mapping compared
    //    to the natural data mapping
    return data_[i] + ptr_offset_;
  }
};

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // SUPPORT_VIEW_HPP