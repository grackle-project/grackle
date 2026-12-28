
# overwrite the global variable that controls where the binaries compiled in
# this directory are placed
# -> because this file is only read by CMake via add_subdirectory and we are
#    are not making a CACHE variable, this won't affect anything outside of
#    this directory
# -> for a build directory, <build>, this places the binaries at 
#    <build>/examples
# -> assuming that the build-directory is at the root level of the grackle
#    repository, then executing the examples from within the examples directory
#    should ensure that the paths to the datafiles are correct
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../../examples)

get_property(_languages GLOBAL PROPERTY ENABLED_LANGUAGES)

if("C" IN_LIST _languages)
  add_executable(c_example c_example.c)
  target_link_libraries(c_example Grackle::Grackle)
  
  add_executable(c_local_example c_local_example.c)
  target_link_libraries(c_local_example Grackle::Grackle)
endif()

add_executable(cxx_example cxx_example.cpp)
target_link_libraries(cxx_example Grackle::Grackle)
target_compile_features(cxx_example PUBLIC cxx_std_11)

# the following example is compiled even without OpenMP
# -> without OpenMP, the capabilities are limited
# -> however, it's still a useful exercise to always compile it in order to
#    ensure that API tweaks are fully propagated (this has been a problem
#    in the past)
add_executable(cxx_omp_example cxx_omp_example.cpp)
target_link_libraries(cxx_omp_example
  Grackle::Grackle
  $<$<BOOL:${GRACKLE_USE_OPENMP}>:OpenMP::OpenMP_CXX>
)
target_compile_features(cxx_omp_example PUBLIC cxx_std_20)

if (GRACKLE_USE_DOUBLE AND "Fortran" IN_LIST _languages)
  # we don't really have a good reason for why this disabled. This should
  # really be fixed to work in single precision

  # the following target uses -O1 optimization because problems can arise with
  # higher levels of optimization. A comment in fortran_example.F provides more
  # details about the problems
  add_executable(fortran_example fortran_example.F)
  target_compile_options(fortran_example PRIVATE "-O1")
  target_link_libraries(fortran_example Grackle::Grackle)
endif()
