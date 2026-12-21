//===----------------------------------------------------------------------===//
//
// See the LICENSE file for license and copyright information
// SPDX-License-Identifier: NCSA AND BSD-3-Clause
//
//===----------------------------------------------------------------------===//
///
/// @file
/// Check correctness of GRIMPL_NS::SharedPtr<T>
///
//===----------------------------------------------------------------------===//

// Standard Library includes
#include <stdio.h>

#include <type_traits>

// External Includes
#include <gtest/gtest.h>  // Include GoogleTest and related libraries/headers

// Local Includes
#include "support/shared_ptr.hpp"
#include "support/status_reporting.hpp"

using GRIMPL_NS::SharedPtr;

// this is used to test properties of both SharedPtr
// (this is type-parameterized because we might start using it to test Views
// that own data)
template <typename SharedConstructT>
class SharedConstructTest : public testing::Test {
  long n_deleted_ = 0;
  long n_created_ = 0;

public:
  SharedConstructT create_nonempty() {
    // get the pointer to the deletion_counter
    long* deletion_counter_ptr = &n_deleted_;
    [[maybe_unused]] long creation_num = n_created_;
    n_created_++;

    if constexpr (std::is_same_v<SharedConstructT, SharedPtr<long>>) {
      // allocate the pointer
      long* new_dev_ptr = new long;

      // allocate the deleter
      auto deleter = [deletion_counter_ptr](long* dev_ptr) {
        (*deletion_counter_ptr)++;
        delete dev_ptr;
      };
      return {new_dev_ptr, deleter};
    } else {
      static_assert(GRIMPL_NS::always_false<SharedConstructT>,
                    "received unexpected type");
    }

    GR_INTERNAL_ERROR("SHOULD BE UNREACHABLE");
  }

  int num_deleted() const { return n_deleted_; }
};

using MyTypes = ::testing::Types<SharedPtr<long>>;
TYPED_TEST_SUITE(SharedConstructTest, MyTypes);

TYPED_TEST(SharedConstructTest, CheckEmptyHost) {
  TypeParam empty_shared_resource;
  EXPECT_FALSE(bool(empty_shared_resource));
}

TYPED_TEST(SharedConstructTest, NonEmptyDestructorReleaseOwnership) {
  {
    TypeParam shared_resource = this->create_nonempty();

    // make sure the construct reports that it's not empty
    EXPECT_TRUE(bool(shared_resource))
        << "should report that the construct isn't empty";

    // at this point nothing should have been free-ed
    ASSERT_EQ(this->num_deleted(), 0) << "SANITY CHECK";
  }
  ASSERT_EQ(this->num_deleted(), 1)
      << "the deleter should be called (1 time) after the construct goes out "
      << "of scope";
}

TYPED_TEST(SharedConstructTest, NonEmptyResetReleaseOwnership) {
  TypeParam shared_resource = this->create_nonempty();

  // make sure the construct reports that it's not empty
  EXPECT_TRUE(bool(shared_resource))
      << "should report that the construct isn't empty (on the host)";

  ASSERT_EQ(this->num_deleted(), 0)
      << "SANITY CHECK (nothing should have been free-ed yet)";

  shared_resource.reset();

  ASSERT_EQ(this->num_deleted(), 1)
      << "the deleter should be called (1 time) after the construct releases "
      << "ownership via the reset() method";
}

TYPED_TEST(SharedConstructTest, CopyConstructEmpty) {
  TypeParam empty_shared_resource;

  // the disabled linter check on the next line is telling us that the code
  // would be faster if we got rid of the instance named copy and perform all
  // checks directly on empty_shared_resource (from a performance stand-point
  // it's completely correct as long as the test that we perform is successful)
  // NOLINTNEXTLINE(performance-unnecessary-copy-initialization)
  TypeParam copy(empty_shared_resource);

  EXPECT_FALSE(bool(empty_shared_resource)) << "the original should be empty";
  EXPECT_FALSE(bool(copy)) << "the copy also should be empty";
}

TYPED_TEST(SharedConstructTest, CopyConstructNonEmpty) {
  TypeParam shared_resource = this->create_nonempty();
  TypeParam copy(shared_resource);

  EXPECT_TRUE(bool(shared_resource)) << "the original shouldn't be empty";
  EXPECT_TRUE(bool(copy)) << "the copy also shouldn't be empty";
  EXPECT_EQ(shared_resource.get(), copy.get())
      << "the original and copy should both share ownership over the same ptr";

  ASSERT_EQ(this->num_deleted(), 0)
      << "SANITY CHECK (nothing should have been free-ed yet)";
  copy.reset();
  ASSERT_EQ(this->num_deleted(), 0)
      << "Nothing should be freed while there's still an owner of the ptr";
  shared_resource.reset();
  ASSERT_EQ(this->num_deleted(), 1) << "Memory leak";
}

TYPED_TEST(SharedConstructTest, MoveConstructEmpty) {
  TypeParam empty_shared_resource;
  TypeParam empty_shared_resource2(std::move(empty_shared_resource));

  // the next line is validating behavior in the exact circumstance that the
  // disabled lint seeks to avoid
  // NOLINTNEXTLINE(bugprone-use-after-move, hicpp-invalid-access-moved)
  EXPECT_FALSE(bool(empty_shared_resource)) << "the original should be empty";

  // check variable where value was moved to
  EXPECT_FALSE(bool(empty_shared_resource2))
      << "the move-constructed instance also should be empty";
}

TYPED_TEST(SharedConstructTest, MoveConstructNonEmpty) {
  TypeParam shared_resource = this->create_nonempty();
  TypeParam shared_resource2(std::move(shared_resource));

  // the next line is validating behavior in the exact circumstance that the
  // disabled lint seeks to avoid
  // NOLINTNEXTLINE(bugprone-use-after-move, hicpp-invalid-access-moved)
  EXPECT_FALSE(bool(shared_resource)) << "original should be empty";

  // check variable where value was moved to
  EXPECT_TRUE(bool(shared_resource2))
      << "move constructed instance shouldn't be empty";

  // validate that deleter is ONLY called after there are no remaining owners
  ASSERT_EQ(this->num_deleted(), 0)
      << "SANITY CHECK (nothing should have been free-ed yet)";
  shared_resource2.reset();
  ASSERT_EQ(this->num_deleted(), 1)
      << "this failure probably indicates a memory leak";
}

TYPED_TEST(SharedConstructTest, SelfCopyAssign) {
  // this may seem silly, but this is a corner case we should explicitly test
  // (for context, doing a self-move-assignment usually just isn't done)
  TypeParam shared_resource = this->create_nonempty();
  ASSERT_EQ(this->num_deleted(), 0) << "SANITY CHECK";

  // do the self assign
  // ------------------
  // - we need to disable compiler warnings and lints for this test.
  // - these warnings/lints discourage this operation because a self-asign
  //   shouldn't change anything about the instance being self-assigned (i.e.
  //   this is the invariant this test is actually checking) and would just
  //   waste CPU cycles

#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wself-assign-overloaded"
#endif

  // NOLINTNEXTLINE(misc-redundant-expression, clang-diagnostic-self-assign-overloaded)
  shared_resource = shared_resource;

#ifdef __clang__
#pragma clang diagnostic pop
#endif
  ASSERT_EQ(this->num_deleted(), 0)
      << "the internal reference count erroneously hit 0 during the operation";

  // now confirm that releasing the resource creates the appropriate result
  shared_resource.reset();
  ASSERT_EQ(this->num_deleted(), 1) << "Memory leak";
}

TYPED_TEST(SharedConstructTest, CopyAssignEmptyToEmpty) {
  TypeParam empty_1;
  TypeParam empty_2;

  // perform copy assignment
  empty_2 = empty_1;

  EXPECT_FALSE(bool(empty_1));
  EXPECT_FALSE(bool(empty_2));
}

TYPED_TEST(SharedConstructTest, CopyAssignNonEmptyToNonEmpty) {
  TypeParam shared_resource_1 = this->create_nonempty();
  TypeParam shared_resource_2 = this->create_nonempty();

  EXPECT_NE(shared_resource_1.get(), shared_resource_2.get())
      << "SANITY CHECK!";
  ASSERT_EQ(this->num_deleted(), 0)
      << "SANITY CHECK (nothing should have been deleted yet)";

  long* pre_assign_wrapped_1 = shared_resource_1.get();

  // perform copy assignment
  shared_resource_2 = shared_resource_1;

  ASSERT_EQ(this->num_deleted(), 1)
      << "The deleter should have been invoke for the resource previously "
      << "tracked by shared_resource2";

  EXPECT_TRUE(bool(shared_resource_1))
      << "shared_resource_1 shouldn't be empty";
  EXPECT_TRUE(bool(shared_resource_2))
      << "shared_resource_2 shouldn't be empty";
  EXPECT_EQ(shared_resource_1.get(), pre_assign_wrapped_1)
      << "the value wrapped by shared_resource_1 should not have changed";
  EXPECT_EQ(shared_resource_1.get(), shared_resource_2.get())
      << "shared_resource_1 and shared_resource_2 should wrap the same value";

  // validate that the deleter is only called after there are no remaining
  // owners
  shared_resource_1.reset();
  ASSERT_EQ(this->num_deleted(), 1)
      << "Nothing should have been deleted since the last time we checked "
      << "num_deleted while there's still an owner of the resource";
  shared_resource_2.reset();
  ASSERT_EQ(this->num_deleted(), 2) << "Memory leak";
}

TYPED_TEST(SharedConstructTest, MoveAssignEmptyToEmpty) {
  TypeParam empty_1;
  TypeParam empty_2;

  // perform move assignment
  empty_2 = std::move(empty_1);

  // the next line is validating behavior in the exact circumstance that linting
  // seeks to avoid
  // NOLINTNEXTLINE(bugprone-use-after-move, hicpp-invalid-access-moved)
  EXPECT_FALSE(bool(empty_1));
  EXPECT_FALSE(bool(empty_2));
}

TYPED_TEST(SharedConstructTest, MoveAssignNonEmpty) {
  TypeParam shared_resource_1 = this->create_nonempty();
  TypeParam shared_resource_2 = this->create_nonempty();

  EXPECT_NE(shared_resource_1.get(), shared_resource_2.get())
      << "SANITY CHECK!";
  ASSERT_EQ(this->num_deleted(), 0)
      << "SANITY CHECK (nothing should have been deleted yet)";

  long* pre_assign_wrapped_1 = shared_resource_1.get();

  // perform move assignment
  shared_resource_2 = std::move(shared_resource_1);

  ASSERT_EQ(this->num_deleted(), 1)
      << "The deleter should have been invoke for the ptr previously "
      << "tracked by shared_resource_2";

  // the next line is validating behavior in the exact circumstance that
  // linting seeks to avoid
  // NOLINTNEXTLINE(bugprone-use-after-move, hicpp-invalid-access-moved)
  EXPECT_FALSE(bool(shared_resource_1)) << "shared_resource_1 should be empty";

  ASSERT_EQ(this->num_deleted(), 1)
      << "the data previously managed by shared_resource_2 should have been "
      << "deleted during the move operation.";

  // check variable where value was moved to
  EXPECT_TRUE(bool(shared_resource_2))
      << "shared_resource_2 shouldn't be empty";
  EXPECT_EQ(shared_resource_2.get(), pre_assign_wrapped_1)
      << "move assignment should transfer ownership from shared_resource_1 to "
      << "shared_resource_2";

  // validate that the deleter is only called after there are no remaining
  // owners
  shared_resource_2.reset();
  ASSERT_EQ(this->num_deleted(), 2) << "Memory leak";
}