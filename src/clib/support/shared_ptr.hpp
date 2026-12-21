//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Declares/defines @ref SharedPtr
///
//===----------------------------------------------------------------------===//
#ifndef SUPPORT_SHARED_PTR_HPP
#define SUPPORT_SHARED_PTR_HPP

#include "support/config.hpp"
#include "support/status_reporting.hpp"

// First, we need to implement logic for thread-safe atomic reference counting
// (if using GPUs, this reference counting only happens on the host)
// - unfortunately, C/C++ have lots of libraries/programming models for
//   multithreading that are NOT explicitly compatible with each other (e.g.
//   OpenMP vs pthreads vs std::threads)
// - while compiler/library authors typically try to do the **right thing** and
//   things as compatible as possible, it would be better to avoid relying
//   upon this.
// - thus, we write lightweight wrappers for atomic reference counting that are
//   implemented in terms of the atomic appropriate for the parallelism backend
//
// In the future:
// - if we fully embrace Kokkos, we should use the atomic wrappers that they
//   directly provide
// - if we don't fully embrace Kokkos, consider using desul which provides the
//   implementation for Kokkos's atomic wrappers. We probably only want to do
//   this after fully embracing CMake (and we'd auto-install desul)

// determine whether to use OpenMP directives or std::atomic from the C++
// standard library
#if defined(_OPENMP) && _OPENMP < 201307
// there's a small chance that we may need to handle some special cases
// for a small subset of compilers that don't fully support all of OpenMP 4.0
// but do support the features we use (this is fairly unlikely)
//
// I **THINK** we could make things work with OpenMP 3.1 features, but
// the majority of OpenMP 4.0 features (including the ones we need)
#error "Grackle only supports versions of OpenMP 4.0 and newer"
#elif defined(_OPENMP)
#define GRIMPL_USE_CPPSTD_ATOMICS 0
#else
#define GRIMPL_USE_CPPSTD_ATOMICS 1
#endif

// It's now time to declare the logic for reference counting. This logic
// is implemented in terms of the following constructs

/// @typedef GR_IMPL::host_rc_detail::RefCountType
/// @brief An alias of the type for encoding atomic reference counts

/// @fn long GR_IMPL::host_rc_detail::increment(RefCountType* c) noexcept
/// @brief atomically increment the reference count and return the old value

/// @fn long GR_IMPL::host_rc_detail::decrement(RefCountType* c) noexcept
/// @brief atomically decrement the reference count and return the old value

// A brief note on memory ordering
// -------------------------------
// Broadly speaking, the way that memory is synchronized and the precies
// execution-order of instruction between differernt threads is not a
// non-trivial subject. Programmers typically specify their expectations through
// the use of memory fences and/or attaching a "memory order" to an atomic
// operation
//
// For simplicity/safety our implementation typically uses the strictest kind
// of ordering: "sequentially-consistent ordering." While, it's well known you
// can get slightly better performance in reference counting with other kinds
// of memory ordering (if performance becomes an issue)

#if GRIMPL_USE_CPPSTD_ATOMICS == 0

// reminder: this only uses atomic-machinery introduced by OpenMP 4.0
// -> if we wanted to support a memory fence, that would involve using
//    `# pragma omp flush`
// -> it isn't for us to explicitly do this thanks to our use of the
//    `seq_cst` clause

namespace GRIMPL_NAMESPACE_DECL {
namespace host_rc_detail {

using RefCountType = long;

// clang-format off: we use formatting from official OMP Examples
inline long increment(RefCountType* c) noexcept {
  long out;
  #pragma omp atomic capture seq_cst
  { out = *c; *c += 1; }
  return out;
}

inline long decrement(RefCountType* c) noexcept {
  long out;
  #pragma omp atomic capture seq_cst
  { out = *c; *c -= 1; }
  return out;
}

// clang-format on

}  // namespace host_rc_detail
}  // namespace GRIMPL_NAMESPACE_DECL

#else  // GRIMPL_USE_CPPSTD_ATOMICS == 1

#include <atomic>

namespace GRIMPL_NAMESPACE_DECL {
namespace host_rc_detail {

using RefCountType = std::atomic<long>;

inline long increment(RefCountType* c) noexcept {
  return c->fetch_add(1L, std::memory_order_seq_cst);
}

inline long decrement(RefCountType* c) noexcept {
  return c->fetch_add(-1L, std::memory_order_seq_cst);
}

}  // namespace host_rc_detail
}  // namespace GRIMPL_NAMESPACE_DECL

#endif
#undef GRIMPL_USE_CPPSTD_ATOMICS

namespace GRIMPL_NAMESPACE_DECL {
namespace detail {

/// \brief Helps implement @ref SharedPtr
///
/// The term "control block" is used to describe the analogous data structure
/// that is used in [typical
/// implementations](https://en.cppreference.com/cpp/memory/shared_ptr#Implementation_notes)
/// of `std::shared_ptr`
///
/// In more detail, a control block tracks:
/// - the managed handle or pointer
/// - the deleter
/// - the reference count
class ControlBlock {
  host_rc_detail::RefCountType ref_count_;

protected:
public:
  ControlBlock() noexcept : ref_count_{1L} {}

  virtual ~ControlBlock() noexcept {}

  /// @brief increment reference count
  GRIMPL_FORCE_INLINE void increment_count() noexcept {
    long preincrement_val = host_rc_detail::increment(&ref_count_);
    GR_INTERNAL_REQUIRE(preincrement_val >= 1L, "invariant is violated");
  }

  /// @brief decrement ref count & trigger destructor of `this` if the count
  ///     hits 0
  GRIMPL_FORCE_INLINE void decrement_count() noexcept {
    long predecrement_val = host_rc_detail::decrement(&ref_count_);
    GR_INTERNAL_REQUIRE(predecrement_val >= 1L, "invariant is violated");
    if (predecrement_val == 1L) delete this;
  }
};

template <typename PtrType, typename Deleter>
class ControlBlockImpl : public ControlBlock {
  PtrType managed_;
  Deleter deleter_;

public:
  ControlBlockImpl(PtrType& m, Deleter& d)
      : ControlBlock(), managed_{m}, deleter_{d} {}

  ~ControlBlockImpl() { deleter_(managed_); }
};

}  // namespace detail

/// @brief Wraps a pointer while providing shared object semantics
///
/// This is like a `std::shared_ptr`, except that:
/// - it will be capable of supporting device pointers
/// - internal reference counts are explicitly compatible with OpenMP (using
///   std::shared_ptr with OpenMP, probably does the right thing, but that
///   isn't a guarantee)
/// - it does not support weak_ptr or any kind of analogue
///
/// Purpose
/// -------
/// This is primarily intended to help us implement Views that manage their own
/// data. If we fully embrace Kokkos, we could probably remove most of our
/// usage of this type.
///
/// Device Pointer Support
/// ----------------------
/// Suppose that you create an instance of `SharedPtr` on the host that manages
/// a pointer on the device. The basic premise is that the `SharedPtr` object
/// can be copied to device memory when launching a kernel by either
/// - passing the `SharedPtr` by value as an argument of the GPU kernel or
/// - having the `SharedPtr` be a data member (or a data member of a data member
///   ...) of an object passed by value as an argument of the GPU kernel
/// During the execution of that GPU kernel, the copy of the `SharedPtr` that
/// was temporarily copied to GPU memory can be used in just about any normal
/// way (e.g. you can copy it, you can get the pointer, you can dereference it).
///
/// It's worth mentioning that during the execution of that GPU kernel, the copy
/// of the SharedPtr that was temporarily copied to GPU memory suspends
/// reference counting. In normal use, this is okay because
/// - the net change in `SharedPtrs` objects within the kernel call is 0
///   (Before the kernel call there are 0 copies in GPU memory. When the kernel
///   is called and during the kernel-call 1 or more copies of the `SharedPtr`
///   object is made. At the end of the kernel, all of the copies of the
///   `SharedPtr` in GPU memory have to be destroyed)
/// - the caller is responsible for either ensuring that at least one copy of
///   the `SharedPtr` on the host isn't destroyed until after the kernel
///   finishes (or to use a deleter that calls a function like `cudaFreeAsync`
///   that delays the memory deallocation until after the kernel is complete)
///
/// The only "hole" in this programming model is if you try to allocate a
/// `SharedPtr` that lives its whole life in device memory. If you are using
/// `SharedPtr`s and `View`s to manage all device memory, this would only come
/// up if you tried to make a `SharedPtr<SharedPtr<...>>`, `View<View<...>>`,
/// `SharedPtr<View<...>>`, or  `View<SharedPtr<...>>`
///
/// @note
/// When it comes time to support device pointer, we may want to consider
/// explicitly adding a memory-space template argument
template <typename T>
class SharedPtr {
  T* wrapped_;                ///< The wrapped pointer
  detail::ControlBlock* cb_;  ///< The control block

  template <class U>
  friend class SharedPtr;

public:
  using element_type = std::remove_extent_t<T>;

  /// @brief Default constructor (creates an "empty" instance)
  GRIMPL_FUNCTION SharedPtr() : wrapped_{nullptr}, cb_{nullptr} {}

  /// @brief Primary constructor
  ///
  /// @p d is a callback function-like object that is used deallocate @p ptr
  /// when all SharedPtr instances that wrap @p ptr release ownership. The
  /// callback will be invoked as `d(ptr)`
  ///
  /// @param ptr the pointer to be managed by the constructed instance
  /// @param d A deleter object used to destroy the pointer
  ///
  /// @warning
  /// Passing a @p ptr that is already owned by another SharedPtr leads to
  /// undefined behavior
  template <typename Deleter>
  SharedPtr(T* ptr, Deleter d)
      // NOLINTNEXTLINE(clang-analyzer-unix.DynamicMemoryModeling, clang-analyzer-cplusplus.NewDelete)
      : wrapped_{ptr}, cb_{new detail::ControlBlockImpl<T*, Deleter>(ptr, d)} {}

  /// @brief Destructor
  GRIMPL_FUNCTION ~SharedPtr() noexcept { reset(); }

  /// @brief Aliasing Constructor
  ///
  /// Creates a new SharedPtr that shares the ownership properties initially
  /// held by the @p r argument, while wrapping and providing access to the
  /// distinct/unmanaged pointer @p ptr (e.g. if the constructed object is
  /// called `obj`, `obj.get()` will return @p ptr ). If the constructed object
  /// is the last one in the group of related owners to go out of scope, it will
  /// call the deleter for the managed object. It's the caller's resposibility
  /// to ensure that @p ptr remains valid for the duration of the constructed
  /// object's existence.
  ///
  /// This is typically used for a @p ptr that is a subobject of the object
  /// managed by @p r or is an alias of ``r.get()``
  template <class Y>
  SharedPtr(const SharedPtr<Y>& r, element_type* ptr)
      : wrapped_{ptr}, cb_{nullptr} {
    GRIMPL_IF_ON_HOST(r.cb_->increment_count();)
    cb_ = r.cb_;
  }

  /// @brief Aliasing Constructor
  ///
  /// This is just like the other aliasing constructor except that @p r is
  /// modified such that it is empty (i.e. `bool(r) == false`) and
  /// ``r.get()==nullptr``
  template <class Y>
  SharedPtr(SharedPtr<Y>&& r, element_type* ptr) : wrapped_{ptr}, cb_{r.cb_} {
    r.wrapped_ = nullptr;
    r.cb_ = nullptr;
  }

  /// @brief Copy Constructor
  GRIMPL_FUNCTION SharedPtr(const SharedPtr& other) noexcept
      : wrapped_{other.wrapped_}, cb_{other.cb_} {
    if (cb_ != nullptr) {
      // the lint that we disabled below is warning about using memory after
      // it's freed. However, the fact that we always initialize the cb_ to
      // nullptr and that we only decrement the reference count if we overwrite
      // cb_ immediately afterwards means that it's impossible for this scenario
      // to arise
      // NOLINTBEGIN(clang-analyzer-cplusplus.NewDelete)
      GRIMPL_IF_ON_HOST(cb_->increment_count();)
      // NOLINTEND(clang-analyzer-cplusplus.NewDelete)
    }
  }

  /// @brief Move Constructor
  GRIMPL_FUNCTION SharedPtr(SharedPtr&& other) noexcept
      : wrapped_{other.wrapped_}, cb_{other.cb_} {
    other.wrapped_ = nullptr;
    other.cb_ = nullptr;
  }

  /// @brief Copy Assignment
  GRIMPL_FUNCTION SharedPtr& operator=(const SharedPtr& other) noexcept {
    // care needs to be taken for self-assignment when `this` is the ONLY owner
    // of a resource (it would be bad if a naive implementation decremented the
    // reference count to zero before trying to increment it)
    // -> at the time of writing, the rest of the implementation actually
    //    makes this branch unnecessary.
    // -> For now, we explicitly handle this case, since its more idiomatic
    //    (plus it addresses the associated clang-tidy warning)
    if (this == &other) return *this;

    // the different_control_blocks check is a minor optimization. It lets us
    // avoid an unnecessary pair of atomic increments and decrements (the fact
    // they are atomic makes the operation more expensive). This is a no-brainer
    // since we already branch based on whether cb_ or other.cb_ are nullptrs
    bool different_control_blocks = cb_ != other.cb_;
    if (different_control_blocks && (other.cb_ != nullptr)) {
      GRIMPL_IF_ON_HOST(other.cb_->increment_count();)
    }
    if (different_control_blocks && (cb_ != nullptr)) {
      GRIMPL_IF_ON_HOST(cb_->decrement_count();)
    }
    cb_ = other.cb_;
    wrapped_ = other.wrapped_;
    return *this;
  }

  /// @brief Move Assignment
  GRIMPL_FUNCTION SharedPtr& operator=(SharedPtr&& other) noexcept {
    reset();      // <- release current ownership of resource (if any)
    swap(other);  // <- transfer any owned resource from other & make it empty
    return *this;
  }

  /// @brief swap the contents of this and other
  GRIMPL_FUNCTION void swap(SharedPtr& other) noexcept {
    decltype(wrapped_) tmp_wrapped = wrapped_;
    wrapped_ = other.wrapped_;
    other.wrapped_ = tmp_wrapped;

    detail::ControlBlock* tmp_cb = cb_;
    cb_ = other.cb_;
    other.cb_ = tmp_cb;
  }

  /// @brief Release ownership of the owned resource (if any)
  ///
  /// This is equivalent to `SharedPtr().swap(*this);`
  GRIMPL_FUNCTION void reset() noexcept {
    // reminder: if the reference count hits 0, the control block automatically:
    //    - destroys wrapped_ (a copy of wrapped is tracked within the control
    //      block for this purpose)
    //    - calls delete on itself
    if (cb_ != nullptr) {
      // NOLINTBEGIN(clang-analyzer-unix.DynamicMemoryModeling, clang-analyzer-cplusplus.NewDelete)
      GRIMPL_IF_ON_HOST(cb_->decrement_count(););
      // NOLINTEND(clang-analyzer-unix.DynamicMemoryModeling, clang-analyzer-cplusplus.NewDelete)
      cb_ = nullptr;
      wrapped_ = nullptr;
    }
  }

  /// @brief Return the stored pointer
  GRIMPL_FUNCTION GRIMPL_FORCE_INLINE T* get() const noexcept {
    return wrapped_;
  }

  /// check if the wrapped pointer is a nullptr
  GRIMPL_FUNCTION explicit operator bool() const noexcept {
    return wrapped_ != nullptr;
  }

  /// @brief Dereference the stored pointer
  ///
  /// @note
  /// For less experienced C++ developers, this is the way to override the
  /// pointer dereference syntax. Suppose you have a SharedPtr called
  /// ``my_ptr``. This method lets you write ``*my_ptr``, which is equivalent to
  /// ``*(my_ptr.get())``
  GRIMPL_FUNCTION GRIMPL_FORCE_INLINE T& operator*() const noexcept {
    return *wrapped_;
  }

  /// @brief Dereference the stored pointer
  ///
  /// @note
  /// For less experienced C++ developers, this is the way to override the
  /// pointer subscripting syntax. Suppose you have a SharedPtr called
  /// ``my_ptr``. This method lets you write ``my_ptr[i]`` (where ``i`` is a
  /// non-negative index), which is equivalent to ``(my_ptr.get())[i]``
  GRIMPL_FUNCTION GRIMPL_FORCE_INLINE element_type& operator[](
      std::ptrdiff_t idx) const {
    return wrapped_[idx];
  }
};

}  // namespace GRIMPL_NAMESPACE_DECL

#endif  // SUPPORT_SHARED_PTR_HPP