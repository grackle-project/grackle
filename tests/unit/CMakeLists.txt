# declare unit and integration tests
# ==================================

# NOTE: the testdeps target is defined within ../grtestutils/CMakeLists.txt
add_executable(testError support/test_error.cpp)
target_link_libraries(testError testdeps)
gtest_discover_tests(testError)

add_executable(testExpected support/test_expected.cpp)
target_link_libraries(testExpected testdeps)
gtest_discover_tests(testExpected)

add_executable(testFrozenKeyIdxBiMap
  support/test_unit_hash.cpp support/test_unit_FrozenKeyIdxBiMap.cpp)
target_link_libraries(testFrozenKeyIdxBiMap testdeps)
gtest_discover_tests(testFrozenKeyIdxBiMap)

add_executable(runIndexHelperTests support/test_index_helper.cpp)
target_link_libraries(runIndexHelperTests testdeps)
gtest_discover_tests(runIndexHelperTests)

add_executable(runInterpolationTests
  test_unit_interpolators.cpp test_interp_grid.cpp)
target_link_libraries(runInterpolationTests testdeps)
gtest_discover_tests(runInterpolationTests)

add_executable(runMathTests
  math/test_integrate.cpp
  math/test_linalg.cpp
  math/test_cubic_eqn_root.cpp
  math/test_root_finding.cpp)
target_link_libraries(runMathTests testdeps)
gtest_discover_tests(runMathTests)

add_executable(runGrainSpeciesIntoTests test_grain_species_info.cpp)
target_link_libraries(runGrainSpeciesIntoTests testdeps)
gtest_discover_tests(runGrainSpeciesIntoTests)

add_executable(runChemModelTests
  chem_model/test_chemsp_props.cpp
  chem_model/test_parse_roman.cpp
  chem_model/test_sp_lut_consistency.cpp
  chem_model/test_rxn_eqn_props.cpp)
target_link_libraries(runChemModelTests testdeps)
gtest_discover_tests(runChemModelTests)

add_executable(testPartMap support/test_unit_PartMap.cpp)
target_link_libraries(testPartMap testdeps)
gtest_discover_tests(testPartMap)

add_executable(runStatusReporting support/test_status_reporting.cpp)
target_link_libraries(runStatusReporting testdeps)
gtest_discover_tests(runStatusReporting)

add_executable(testView support/test_View.cpp)
target_link_libraries(testView testdeps)
gtest_discover_tests(testView)

# these may be slightly more of an integration test than a unit test
add_executable(runVisitorTests test_visitor.cpp)
target_link_libraries(runVisitorTests testdeps)
gtest_discover_tests(runVisitorTests)

# tests of the API functions
# -> one might argue that these are better classified as integration or
#    system tests tests than as unit-test.
# -> the line is a little blurry because these are the most minimal tests of
#    the API
add_executable(runApiTests
  test_api_ratequery.cpp test_dynamic_chem_param_api.cpp test_inject_pathway.cpp)
target_link_libraries(runApiTests testdeps)
gtest_discover_tests(runApiTests)

# this target tests that the members of the chemistry_data struct can be
# accessed through the "dynamic api." The test cases in this target are
# "special" since they invoke shell commands, which involves the equivalent of
# calling fork/exec or posix_spawn. There is a remote chance this could create
# problems for "death-tests", so these test-cases should remain separate from
# the rest of the gtest framework
add_executable(runSyncedChemistryData test_chemistry_struct_synced.cpp)
target_link_libraries(runSyncedChemistryData testdeps)
target_compile_definitions(runSyncedChemistryData
  PRIVATE
    READER_PATH=${PROJECT_SOURCE_DIR}/tests/scripts/castxml_output_reader.py
    XML_PATH=${CMAKE_CURRENT_BINARY_DIR}/grackle.h.xml
)
# every (re)build runSyncedChemistryData triggers this custom command:
# -> the castxml_wrapper.py script forwards all arguments to the castxml tool,
#    if the tool is installed. Otherwise, it injects an empty file at the output
#    location
# -> the information in the XML-file is always produced from the same version of
#    the header file used to compile runSyncedChemistryData (even if the header
#    file is modified)
add_custom_command(
  TARGET runSyncedChemistryData POST_BUILD
  COMMAND ${PROJECT_SOURCE_DIR}/tests/scripts/castxml_wrapper.py
                  -c
                  -I${GRACKLE_GENERATED_PUBLIC_HEADERS}
                  -x c++
                  --castxml-cc-gnu g++
                  --castxml-output=1
                  -o "grackle.h.xml"
                  ${PROJECT_SOURCE_DIR}/src/include/grackle.h
  BYPRODUCTS "grackle.h.xml"
  VERBATIM
)

gtest_discover_tests(runSyncedChemistryData)
