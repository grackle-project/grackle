# declare system tests (aka end2end tests)
# ========================================

# NOTE: the testdeps target is defined within ../grtestutils/CMakeLists.txt

add_executable(runSystemTests
  test_ghost_zone.cpp
  test_shielding_and_rt_mask.cpp
)
target_link_libraries(runSystemTests testdeps)
gtest_discover_tests(runSystemTests)
