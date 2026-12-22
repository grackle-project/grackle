//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// add some basic tests of the View type
///
//===----------------------------------------------------------------------===//

#include <gtest/gtest.h>
#include <algorithm>  // std::fill, std::for_each
#include <array>
#include <cstdint>
#include <memory>
#include <vector>
#include <utility>  // std::move

#include "gtest/gtest.h"
#include "support/View.hpp"
#include "support/config.hpp"

TEST(View, Empty1D) {
  GRIMPL_NS::View<double*> empty_view;
  EXPECT_EQ(empty_view.data(), nullptr);
  EXPECT_FALSE(bool(empty_view));
}

TEST(View, Simple1D) {
  int arr[3] = {8, -3, 6};
  GRIMPL_NS::View<int*> v(arr, 3);

  EXPECT_TRUE(bool(v));
  EXPECT_EQ(arr, v.data());
  EXPECT_EQ(v.extent(0), 3);
  EXPECT_EQ(v(0), 8);
  EXPECT_EQ(v(1), -3);
  EXPECT_EQ(v(2), 6);
}

TEST(View, Simple1DConstCast) {
  int arr[3] = {8, -3, 6};
  GRIMPL_NS::View<int*> v(arr, 3);

  GRIMPL_NS::View<const int*> v_const = v;

  EXPECT_EQ(arr, v_const.data());
  EXPECT_EQ(v_const.extent(0), 3);
  EXPECT_EQ(v_const(0), 8);
  EXPECT_EQ(v_const(1), -3);
  EXPECT_EQ(v_const(2), 6);

  arr[0] = 0;
  v(2) = -6;
  EXPECT_EQ(v_const(0), 0);
  EXPECT_EQ(v_const(1), -3);
  EXPECT_EQ(v_const(2), -6);
}

TEST(View, ManagedSimple1D) {
  GRIMPL_NS::View<int*> v("v-array", 3);

  {
    int arr[3] = {8, -3, 6};
    GRIMPL_NS::View<int*> v_tmp(arr, 3);
    GRIMPL_NS::deep_copy(v, v_tmp);
  }

  EXPECT_TRUE(bool(v));
  EXPECT_EQ(v.extent(0), 3);
  EXPECT_EQ(v(0), 8);
  EXPECT_EQ(v(1), -3);
  EXPECT_EQ(v(2), 6);
}

TEST(View, ManagedSimple1DConstCast) {
  GRIMPL_NS::View<int*> v("v-array", 3);

  {
    int arr[3] = {8, -3, 6};
    GRIMPL_NS::View<int*> v_tmp(arr, 3);
    GRIMPL_NS::deep_copy(v, v_tmp);
  }

  GRIMPL_NS::View<const int*> v_const = v;

  EXPECT_EQ(v_const.extent(0), 3);
  EXPECT_EQ(v_const(0), 8);
  EXPECT_EQ(v_const(1), -3);
  EXPECT_EQ(v_const(2), 6);

  v(0) = 0;
  v(2) = -6;
  EXPECT_EQ(v_const(0), 0);
  EXPECT_EQ(v_const(1), -3);
  EXPECT_EQ(v_const(2), -6);
}

TEST(View, Empty2D) {
  GRIMPL_NS::View<float**> empty_view;
  EXPECT_EQ(empty_view.data(), nullptr);
  EXPECT_FALSE(bool(empty_view));
}

// clang-format off:  formatter knows nothing about shape
static const std::array<double, 20> simple_2D_arr_ {
  0, 0, 0, 0,
  0, 0, 1, 0,
  0, 0, 0, 0,
  8, 0, 0, 0,
  0, 0, 0, 17
};
// clang-format on

TEST(View, Simple2D) {
  std::array<double, 20> arr{simple_2D_arr_};

  GRIMPL_NS::View<double**> v(arr.data(), 5, 4);

  EXPECT_EQ(arr.data(), v.data());
  EXPECT_EQ(v.extent(0), 5);
  EXPECT_EQ(v.extent(1), 4);
  EXPECT_EQ(v(3, 0), 8);
  EXPECT_EQ(v(1, 2), 1);
  EXPECT_EQ(v(4, 3), 17);
}

TEST(View, Simple2DConstCast) {
  std::array<double, 20> arr{simple_2D_arr_};

  GRIMPL_NS::View<double**> v(arr.data(), 5, 4);
  GRIMPL_NS::View<const double**> v_const = v;

  EXPECT_EQ(arr.data(), v_const.data());
  EXPECT_EQ(v_const.extent(0), 5);
  EXPECT_EQ(v_const.extent(1), 4);
  EXPECT_EQ(v_const(3, 0), 8);
  EXPECT_EQ(v_const(1, 2), 1);
  EXPECT_EQ(v_const(4, 3), 17);
}

TEST(View, ManagedSimple2D) {
  GRIMPL_NS::View<double**> v("v-array", 5, 4);

  {
    GRIMPL_NS::View<const double**> v_tmp(simple_2D_arr_.data(), 5, 4);
    GRIMPL_NS::deep_copy(v, v_tmp);
  }

  EXPECT_EQ(v.extent(0), 5);
  EXPECT_EQ(v.extent(1), 4);
  EXPECT_EQ(v(3, 0), 8);
  EXPECT_EQ(v(1, 2), 1);
  EXPECT_EQ(v(4, 3), 17);
}

TEST(View, ManagedSimple2DConstCast) {
  GRIMPL_NS::View<double**> v("v-array", 5, 4);

  {
    GRIMPL_NS::View<const double**> v_tmp(simple_2D_arr_.data(), 5, 4);
    GRIMPL_NS::deep_copy(v, v_tmp);
  }

  GRIMPL_NS::View<const double**> v_const = v;

  EXPECT_EQ(v_const.extent(0), 5);
  EXPECT_EQ(v_const.extent(1), 4);
  EXPECT_EQ(v_const(3, 0), 8);
  EXPECT_EQ(v_const(1, 2), 1);
  EXPECT_EQ(v_const(4, 3), 17);
}

TEST(View, Empty3D) {
  GRIMPL_NS::View<const int***> empty_view;
  EXPECT_EQ(empty_view.data(), nullptr);
  EXPECT_FALSE(bool(empty_view));
}

// clang-format off:  formatter knows nothing about shape
static const std::array<float,60> simple_3D_arr_ {
  0,  0,  0,
  0,  0,  0,
  0, -3,  0,
  0,  0,  0,

  0,  0,  0,
  0,  0,  0,
  0,  0,  0,
  0,  0,  0,

  0,  0,  0,
  0,  0,  0,
  0,  0,  0,
  0,  0,  0,

  0,  0,  0,
  9,  0,  0,
  0,  0,  0,
  0,  0,  0,

  0,  0,  0,
  0,  0,  0,
  0,  0,  0,
  0,  0,  1
};
// clang-format on

TEST(View, Simple3D) {
  std::array<float, 60> arr{simple_3D_arr_};
  GRIMPL_NS::View<float***> v(arr.data(), 5, 4, 3);

  EXPECT_EQ(arr.data(), v.data());
  EXPECT_EQ(v.extent(0), 5);
  EXPECT_EQ(v.extent(1), 4);
  EXPECT_EQ(v.extent(2), 3);
  EXPECT_EQ(v(3, 1, 0), 9);
  EXPECT_EQ(v(0, 2, 1), -3);
  EXPECT_EQ(v(4, 3, 2), 1);
}

TEST(View, Simple3DConstCast) {
  std::array<float, 60> arr{simple_3D_arr_};
  GRIMPL_NS::View<float***> v(arr.data(), 5, 4, 3);
  GRIMPL_NS::View<const float***> v_const = v;

  EXPECT_EQ(arr.data(), v_const.data());
  EXPECT_EQ(v_const.extent(0), 5);
  EXPECT_EQ(v_const.extent(1), 4);
  EXPECT_EQ(v_const.extent(2), 3);
  EXPECT_EQ(v_const(3, 1, 0), 9);
  EXPECT_EQ(v_const(0, 2, 1), -3);
  EXPECT_EQ(v_const(4, 3, 2), 1);
}

TEST(View, ManagedSimple3D) {
  GRIMPL_NS::View<float***> v("v-array", 5, 4, 3);

  {
    GRIMPL_NS::View<const float***> v_tmp(simple_3D_arr_.data(), 5, 4, 3);
    GRIMPL_NS::deep_copy(v, v_tmp);
  }

  EXPECT_EQ(v.extent(0), 5);
  EXPECT_EQ(v.extent(1), 4);
  EXPECT_EQ(v.extent(2), 3);
  EXPECT_EQ(v(3, 1, 0), 9);
  EXPECT_EQ(v(0, 2, 1), -3);
  EXPECT_EQ(v(4, 3, 2), 1);
}

TEST(View, ManagedSimple3DConstCast) {
  GRIMPL_NS::View<float***> v("v-array", 5, 4, 3);

  {
    GRIMPL_NS::View<const float***> v_tmp(simple_3D_arr_.data(), 5, 4, 3);
    GRIMPL_NS::deep_copy(v, v_tmp);
  }

  GRIMPL_NS::View<const float***> v_const = v;

  EXPECT_EQ(v_const.extent(0), 5);
  EXPECT_EQ(v_const.extent(1), 4);
  EXPECT_EQ(v_const.extent(2), 3);
  EXPECT_EQ(v_const(3, 1, 0), 9);
  EXPECT_EQ(v_const(0, 2, 1), -3);
  EXPECT_EQ(v_const(4, 3, 2), 1);
}

TEST(FortranView, Empty2D) {
  GRIMPL_NS::FortranView<float**> empty_view;
  EXPECT_EQ(empty_view.data(), nullptr);
}

TEST(FortranView, Empty3D) {
  GRIMPL_NS::FortranView<const int***> empty_view;
  EXPECT_EQ(empty_view.data(), nullptr);
}

TEST(FortranView, Simple2D) {
  // clang-format off:  formatter knows nothing about shape
  double arr[20] = {
    0, 0, 0, 8, 0,
    0, 0, 0, 0, 0,
    0, 1, 0, 0, 0,
    0, 0, 0, 0, 17
  };
  // clang-format on

  GRIMPL_NS::FortranView<double**> v(arr, 5, 4);

  EXPECT_EQ(arr, v.data());
  EXPECT_EQ(v.extent(0), 5);
  EXPECT_EQ(v.extent(1), 4);
  EXPECT_EQ(v(3, 0), 8);
  EXPECT_EQ(v(1, 2), 1);
  EXPECT_EQ(v(4, 3), 17);
}

TEST(FortranView, Simple2DConstCast) {
  // clang-format off:  formatter knows nothing about shape
  double arr[20] = {
    0, 0, 0, 8, 0,
    0, 0, 0, 0, 0,
    0, 1, 0, 0, 0,
    0, 0, 0, 0, 17
  };
  // clang-format on

  GRIMPL_NS::FortranView<double**> v(arr, 5, 4);
  GRIMPL_NS::FortranView<const double**> v_const = v;

  EXPECT_EQ(arr, v_const.data());
  EXPECT_EQ(v_const.extent(0), 5);
  EXPECT_EQ(v_const.extent(1), 4);
  EXPECT_EQ(v_const(3, 0), 8);
  EXPECT_EQ(v_const(1, 2), 1);
  EXPECT_EQ(v_const(4, 3), 17);
}

TEST(FortranView, Simple3D) {
  // clang-format off:  formatter knows nothing about shape
  float arr[60] = {
    0, 0, 0, 0, 0,
    0, 0, 0, 9, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,

    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    -3, 0, 0, 0, 0,
    0, 0, 0, 0, 0,

    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 1
  };
  // clang-format on

  GRIMPL_NS::FortranView<float***> v(arr, 5, 4, 3);

  EXPECT_EQ(arr, v.data());
  EXPECT_EQ(v.extent(0), 5);
  EXPECT_EQ(v.extent(1), 4);
  EXPECT_EQ(v.extent(2), 3);
  EXPECT_EQ(v(3, 1, 0), 9);
  EXPECT_EQ(v(0, 2, 1), -3);
  EXPECT_EQ(v(4, 3, 2), 1);
}

TEST(FortranView, Simple3DConstCast) {
  // clang-format off:  formatter knows nothing about shape
  float arr[60] = {
    0, 0, 0, 0, 0,
    0, 0, 0, 9, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,

    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    -3, 0, 0, 0, 0,
    0, 0, 0, 0, 0,

    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 1
  };
  // clang-format on

  GRIMPL_NS::FortranView<float***> v(arr, 5, 4, 3);
  GRIMPL_NS::FortranView<const float***> v_const = v;

  EXPECT_EQ(arr, v_const.data());
  EXPECT_EQ(v_const.extent(0), 5);
  EXPECT_EQ(v_const.extent(1), 4);
  EXPECT_EQ(v_const.extent(2), 3);
  EXPECT_EQ(v_const(3, 1, 0), 9);
  EXPECT_EQ(v_const(0, 2, 1), -3);
  EXPECT_EQ(v_const(4, 3, 2), 1);
}

//===----------------------------------------------------------------------===//

TEST(Multi1DView, Empty) {
  GRIMPL_NS::Multi1DView<float> empty_view;
  EXPECT_FALSE(bool(empty_view));
}

TEST(Multi1DView, Simple) {
  double row_0[5] = {0, 0, 0, 8, 0};
  double row_1[5] = {0, 0, 0, 0, 0};
  double row_2[5] = {0, 1, 0, 0, 0};
  double row_3[5] = {0, 0, 0, 0, 17};

  double* arr_of_ptr[4] = {row_0, row_1, row_2, row_3};

  GRIMPL_NS::Multi1DView<double> v(arr_of_ptr, 4, 5);

  EXPECT_TRUE(bool(v));
  EXPECT_EQ(v.extent(0), 4);
  EXPECT_EQ(v.extent(1), 5);
  EXPECT_EQ(v(0, 3), 8);
  EXPECT_EQ(v(2, 1), 1);
  EXPECT_EQ(v(3, 4), 17);
}

TEST(Multi1DView, SimpleConstCast) {
  double row_0[5] = {0, 0, 0, 8, 0};
  double row_1[5] = {0, 0, 0, 0, 0};
  double row_2[5] = {0, 1, 0, 0, 0};
  double row_3[5] = {0, 0, 0, 0, 17};

  double* arr_of_ptr[4] = {row_0, row_1, row_2, row_3};

  GRIMPL_NS::Multi1DView<double> v(arr_of_ptr, 4, 5);
  GRIMPL_NS::Multi1DView<const double> v_const = v;

  EXPECT_TRUE(bool(v_const));
  EXPECT_EQ(v_const.extent(0), 4);
  EXPECT_EQ(v_const.extent(1), 5);
  EXPECT_EQ(v_const(0, 3), 8);
  EXPECT_EQ(v_const(2, 1), 1);
  EXPECT_EQ(v_const(3, 4), 17);
}

TEST(Multi1DView, PtrOffset) {
  int64_t row_0[6] = {0, 0, 0, 8, 0, 73};
  int64_t row_1[6] = {0, 1, 0, 0, 0, 0};
  int64_t row_2[6] = {0, 0, 0, 0, 17, 0};

  int64_t* arr_of_ptr[4] = {row_0, row_1, row_2};

  GRIMPL_NS::Multi1DView<int64_t> v(arr_of_ptr, 3, 6);
  EXPECT_TRUE(bool(v));
  EXPECT_EQ(v.extent(0), 3);
  EXPECT_EQ(v.extent(1), 6);

  // now adjust the pointer-offset and shrink ilen
  v.override_ptr_offset_and_ilen(1, 4);
  EXPECT_TRUE(bool(v));
  EXPECT_EQ(v.extent(0), 3);
  EXPECT_EQ(v.extent(1), 4);

  EXPECT_EQ(v(0, 2), 8);
  EXPECT_EQ(v(1, 0), 1);
  EXPECT_EQ(v(2, 3), 17);
}

//===----------------------------------------------------------------------===//

// this acts like a "plugin" for View2DInterfaceTest
template <GRIMPL_NS::DataLayout layout>
struct View2DManager {
  using element_type = double;
  using ViewType = GRIMPL_NS::GeneralView<element_type**, layout>;

private:
  std::vector<std::unique_ptr<element_type[]>> ptrs_;
  std::vector<std::unique_ptr<ViewType>> views_;

public:
  ViewType& make_zero_filled(int extent0, int extent1) {
    int size = extent0 * extent1;
    element_type* p =
        ptrs_.emplace_back(std::make_unique<element_type[]>(size)).get();
    // I think this loop is unnecessary
    for (int i = 0; i < size; i++) {
      p[i] = element_type{0};
    }
    return *views_.emplace_back(
        std::make_unique<ViewType>(p, extent0, extent1));
  }
};

// this acts like a "plugin" for View2DInterfaceTest
// - this deals with managing the creation of View objects that manage their
//   own memory allocations
template <GRIMPL_NS::DataLayout layout>
struct ManagedView2DManager {
  using element_type = double;
  using ViewType = GRIMPL_NS::GeneralView<element_type**, layout>;

private:
  std::vector<std::unique_ptr<ViewType>> views_;

public:
  ViewType& make_zero_filled(int extent0, int extent1) {
    return *views_.emplace_back(
        std::make_unique<ViewType>("my-alloc", extent0, extent1));
  }
};

// this acts like a "plugin" for View2DInterfaceTest
// - this deals with managing the creation and allocations of MultiViews
struct MultiViewManager {
  using element_type = double;
  using ViewType = GRIMPL_NS::Multi1DView<element_type>;

private:
  // This is the allocation
  class Alloc {
    std::vector<element_type*> v_;

  public:
    element_type** data() { return v_.data(); }

    Alloc(int n_ptr, int elem_in_ptr) {
      for (int row_ind = 0; row_ind < n_ptr; row_ind++) {
        element_type* p = v_.emplace_back(new element_type[elem_in_ptr]);
        std::fill(p, p + elem_in_ptr, element_type{0});
      }
    }

    ~Alloc() {
      std::for_each(v_.begin(), v_.end(), [](element_type* p) { delete[] p; });
    }
  };

  std::vector<std::unique_ptr<Alloc>> allocs_;
  std::vector<std::unique_ptr<ViewType>> views_;

public:
  ViewType& make_zero_filled(int extent0, int extent1) {
    Alloc& a = *allocs_.emplace_back(std::make_unique<Alloc>(extent0, extent1));
    return *views_.emplace_back(
        std::make_unique<ViewType>(a.data(), extent0, extent1));
  }
};

// this is a generic test of the interface for a 2D view
// -> ManagerT constructs an instance of the ViewType and ensures that all
//    associated memory allocations will be freed when we go out of scope
// -> At this time, we use this test with a regular ``View`` and ``Multi1DView``
template <typename ManagerT>
class View2DInterfaceTest : public testing::Test {
protected:
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;

  // the manager constructs an instance of ViewType and retains ownership
  // of that type and makes sure all memory is freed in the destructor
  ManagerT manager_;

  // make a view that is filled with zeros
  ViewType& make_zero_filled(int extent0, int extent1) {
    return manager_.make_zero_filled(extent0, extent1);
  }

  // make a view with a well specified shape and well-specified values
  ViewType& make_sample() {
    ViewType& out = manager_.make_zero_filled(3, 2);

    for (int j = 0; j < 2; j++) {
      for (int i = 0; i < 3; i++) {
        out(i, j) = static_cast<element_type>(j * 10 + i);
      }
    }
    return out;
  }

  // confirm that v has all the properties you would expect for the sample view
  // (before it is mutated)
  testing::AssertionResult is_unchanged_sample_view(const ViewType& v) const {
    int extents[2] = {v.extent(0), v.extent(1)};
    if (extents[0] != 3 || extents[1] != 2) {
      testing::AssertionFailure()
          << "v.extent(0) and v.extent(1) are " << extents[0] << " & "
          << extents[1] << "; should be 3 & 2";
    }

    for (int j = 0; j < 2; j++) {
      for (int i = 0; i < 3; i++) {
        element_type expected = static_cast<element_type>(j * 10 + i);
        if (v(i, j) != expected) {
          return testing::AssertionFailure()
                 << "v(" << i << ',' << j << ") is " << v(i, j)
                 << "; should be " << expected;
        }
      }
    }

    return testing::AssertionSuccess();
  }
};

using MyManagerTypes =
    ::testing::Types<View2DManager<GRIMPL_NS::DataLayout::LEFT>,
                     View2DManager<GRIMPL_NS::DataLayout::RIGHT>,
                     ManagedView2DManager<GRIMPL_NS::DataLayout::LEFT>,
                     ManagedView2DManager<GRIMPL_NS::DataLayout::RIGHT>,
                     MultiViewManager>;
TYPED_TEST_SUITE(View2DInterfaceTest, MyManagerTypes);

TYPED_TEST(View2DInterfaceTest, ElementAssign) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;

  ViewType& v = this->make_zero_filled(2, 5);
  EXPECT_EQ(v.extent(0), 2);  // <- sanity check!
  EXPECT_EQ(v.extent(1), 5);  // <- sanity check!

  for (int j = 0; j < 5; j++) {
    for (int i = 0; i < 2; i++) {
      EXPECT_EQ(v(i, j), element_type{0});
    }
  }

  v(0, 2) = element_type{17};
  v(1, 0) = element_type{-3};
  v(1, 1) = element_type{4};
  v(0, 4) = element_type{-100};

  EXPECT_EQ(v(0, 0), element_type{0});
  EXPECT_EQ(v(1, 0), element_type{-3});
  EXPECT_EQ(v(0, 1), element_type{0});
  EXPECT_EQ(v(1, 1), element_type{4});
  EXPECT_EQ(v(0, 2), element_type{17});
  EXPECT_EQ(v(1, 2), element_type{0});
  EXPECT_EQ(v(0, 3), element_type{0});
  EXPECT_EQ(v(1, 3), element_type{0});
  EXPECT_EQ(v(0, 4), element_type{-100});
  EXPECT_EQ(v(1, 4), element_type{0});
}

// this is a quick test to make sure our make_sample helper method does what
// we think it does
TYPED_TEST(View2DInterfaceTest, SampleSanityCheck) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;

  ViewType& v = this->make_sample();
  EXPECT_TRUE(this->is_unchanged_sample_view(v));
}

TYPED_TEST(View2DInterfaceTest, Contig1dPtrMethod) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;
  constexpr GRIMPL_NS::DataLayout layout = ViewType::layout;

  if constexpr (layout != GRIMPL_NS::DataLayout::RIGHT) {
    // skip the test in this configuration (I'm choosing not to use
    // GTEST_SKIP() since that pollutes the output of ctest)
  } else {
    ViewType& v = this->make_sample();

    const int extent_slow_axis = v.extent(0);
    const int extent_contig_axis = v.extent(1);

    // confirm that using contig1d_ptr to access elements produces the same
    // results as regular indexing
    for (int idx_slow = 0; idx_slow < extent_slow_axis; idx_slow++) {
      element_type* ptr = v.contig1d_ptr(idx_slow);
      for (int idx_contig = 0; idx_contig < extent_contig_axis; idx_contig++) {
        EXPECT_EQ(v(idx_slow, idx_contig), ptr[idx_contig]);
      }
    }

    // demonstrate that the referenced memory locations are the same (rather
    // than pointing to different locations with identical values)
    v(1, 0) = -932526533;
    EXPECT_EQ(v.contig1d_ptr(1)[0], -932526533);
  }
}

TYPED_TEST(View2DInterfaceTest, CopyConstruct) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;

  ViewType& v_orig = this->make_sample();
  ViewType v2(v_orig);

  EXPECT_TRUE(this->is_unchanged_sample_view(v2));

  v_orig(1, 1) = element_type{-29};
  EXPECT_EQ(v2(1, 1), element_type{-29});
  v2(0, 0) = -9;
  EXPECT_EQ(v_orig(0, 0), -9);
}

TYPED_TEST(View2DInterfaceTest, CopyConstructEmpty) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;

  ViewType empty_view;
  ViewType v2(empty_view);
  EXPECT_FALSE(bool(v2));
}

TYPED_TEST(View2DInterfaceTest, MoveConstruct) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;

  ViewType& v_orig = this->make_sample();
  ViewType v_tmp(v_orig);
  ViewType v2(std::move(v_tmp));
  // the current state of v_tmp is intentionally left unspecified (by us)

  EXPECT_TRUE(this->is_unchanged_sample_view(v2));

  v_orig(1, 1) = element_type{-29};
  EXPECT_EQ(v2(1, 1), element_type{-29});
  v2(0, 0) = -9;
  EXPECT_EQ(v_orig(0, 0), -9);
}

TYPED_TEST(View2DInterfaceTest, MoveConstructEmpty) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;

  ViewType empty_view;
  ViewType v2(std::move(empty_view));
  EXPECT_FALSE(bool(v2));
}

TYPED_TEST(View2DInterfaceTest, CopyAssign) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;

  ViewType& v = this->make_sample();
  ViewType v_copy_of_orig(v);
  ViewType& v_alt = this->make_zero_filled(3, 4);

  // a quick sanity check!
  EXPECT_EQ(v_alt.extent(0), 3);
  EXPECT_EQ(v_alt.extent(1), 4);
  for (int j = 0; j < 4; j++) {
    for (int i = 0; i < 3; i++) {
      EXPECT_EQ(v_alt(i, j), element_type{0});
    }
  }

  // perform the copy assignment
  v = v_alt;
  // check that v is now a copy of v_alt
  EXPECT_EQ(v.extent(0), 3);
  EXPECT_EQ(v.extent(1), 4);
  for (int j = 0; j < 4; j++) {
    for (int i = 0; i < 3; i++) {
      EXPECT_EQ(v(i, j), element_type{0});
    }
  }

  // demonstrate that v and v_alt reference the same memory
  v_alt(1, 1) = 91;
  EXPECT_EQ(v(1, 1), 91);
  v(0, 2) = 14;
  EXPECT_EQ(v_alt(0, 2), 14);

  // confirm that v_copy_of_orig was totally unaffected by all of this
  EXPECT_TRUE(this->is_unchanged_sample_view(v_copy_of_orig));
}

TYPED_TEST(View2DInterfaceTest, CopyAssignEmpty) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;

  ViewType& v = this->make_sample();
  ViewType v_copy_of_orig(v);
  ViewType empty_view;

  // perform copy assignment
  v = empty_view;

  // check that v is now like empty_view
  EXPECT_FALSE(bool(v));

  // confirm that v_copy_of_orig was totally unaffected by all of this
  EXPECT_TRUE(this->is_unchanged_sample_view(v_copy_of_orig));
}

TYPED_TEST(View2DInterfaceTest, MoveAssign) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;
  using element_type = typename ManagerT::element_type;

  ViewType& v = this->make_sample();
  ViewType v_copy_of_orig(v);
  ViewType& v_alt = this->make_zero_filled(3, 4);

  // a quick sanity check!
  EXPECT_EQ(v_alt.extent(0), 3);
  EXPECT_EQ(v_alt.extent(1), 4);
  for (int j = 0; j < 4; j++) {
    for (int i = 0; i < 3; i++) {
      EXPECT_EQ(v_alt(i, j), element_type{0});
    }
  }

  // perform the move assignment
  // -> to make the test slightly more robust, we move from a temporary copy of
  //    v_alt (since we haven't made a firm choice about the state of a
  //    variable on the RHS of move-assignment after the operation)
  {
    ViewType tmp(v_alt);
    v = std::move(tmp);
  }
  // check that v is now a copy of v_alt
  EXPECT_EQ(v.extent(0), 3);
  EXPECT_EQ(v.extent(1), 4);
  for (int j = 0; j < 4; j++) {
    for (int i = 0; i < 3; i++) {
      EXPECT_EQ(v(i, j), element_type{0});
    }
  }

  // demonstrate that v and v_alt reference the same memory
  v_alt(1, 1) = 91;
  EXPECT_EQ(v(1, 1), 91);
  v(0, 2) = 14;
  EXPECT_EQ(v_alt(0, 2), 14);

  // confirm that v_copy_of_orig was totally unaffected by all of this
  EXPECT_TRUE(this->is_unchanged_sample_view(v_copy_of_orig));
}

TYPED_TEST(View2DInterfaceTest, MoveAssignEmpty) {
  using ManagerT = TypeParam;
  using ViewType = typename ManagerT::ViewType;

  ViewType& v = this->make_sample();
  ViewType v_copy_of_orig(v);
  ViewType empty_view;

  // perform move assignment
  v = std::move(empty_view);

  // check that v is now like empty_view
  EXPECT_FALSE(bool(v));

  // confirm that v_copy_of_orig was totally unaffected by all of this
  EXPECT_TRUE(this->is_unchanged_sample_view(v_copy_of_orig));
}