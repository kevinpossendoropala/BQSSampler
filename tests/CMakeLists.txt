###############################################################
# Tests of BQSSampler, built with -DBQSSAMPLER_TESTING=ON.
#
#   cmake -S . -B build -DBQSSAMPLER_TESTING=ON
#   cmake --build build -j
#   ctest --test-dir build -LE quarantine        # everything that must pass
#   ctest --test-dir build -L quarantine         # known issues (expected to fail)
#
# Labels: unit (GoogleTest), quarantine (the KnownIssue suite: problems that are
# reported and not fixed yet), python (pytest on tests/python).

if(CMAKE_VERSION VERSION_LESS 3.22)
  message(FATAL_ERROR "BQSSAMPLER_TESTING needs CMake >= 3.22 (gtest_discover_tests TEST_FILTER)")
endif()

# ---------------------------------------------------------------
# The analytical Cooper-Frye code and the delta-f table generator, built against
# the same sampler_core as particlizer, so that tests compare one build. Their
# own CMake projects (analytical/, deltaf_coeff_generator/) are left as they are.
# ---------------------------------------------------------------
add_library(ana_core STATIC
  ${PROJECT_SOURCE_DIR}/analytical/options.cpp
  ${PROJECT_SOURCE_DIR}/analytical/cell.cpp
  ${PROJECT_SOURCE_DIR}/analytical/cooper_frye.cpp
)
target_include_directories(ana_core PUBLIC ${PROJECT_SOURCE_DIR}/analytical)
target_link_libraries(ana_core PUBLIC sampler_core)

add_executable(ana ${PROJECT_SOURCE_DIR}/analytical/main_ana.cpp)
target_link_libraries(ana PRIVATE ana_core)

if(OpenMP_CXX_FOUND)
  # deltaf_coeff_generator/main.cpp includes <omp.h> unconditionally
  add_executable(build_df_coeff
    ${PROJECT_SOURCE_DIR}/deltaf_coeff_generator/main.cpp
    ${PROJECT_SOURCE_DIR}/src/numerical_integrator.cpp
    ${PROJECT_SOURCE_DIR}/src/particle_system.cpp
    ${PROJECT_SOURCE_DIR}/src/settings.cpp
    ${PROJECT_SOURCE_DIR}/src/tables.cpp
  )
  target_include_directories(build_df_coeff PRIVATE ${PROJECT_SOURCE_DIR}/include)
  target_link_libraries(build_df_coeff PRIVATE OpenMP::OpenMP_CXX m)
else()
  message(STATUS "OpenMP not found: build_df_coeff (the delta-f table generator) is not built")
endif()

# ---------------------------------------------------------------
# GoogleTest: an installed one if CMake finds it, otherwise the pinned version
# below (the same as CCAKE uses) is downloaded at configure time.
# ---------------------------------------------------------------
find_package(GTest CONFIG QUIET)
if(GTest_FOUND)
  message(STATUS "Tests: using installed GoogleTest ${GTest_VERSION}")
else()
  message(STATUS "Tests: downloading GoogleTest")
  include(FetchContent)
  FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/b796f7d44681514f58a683a3a71ff17c94edb0c1.zip
    URL_HASH SHA256=983a7f2f4cc2a4d75d94ee06300c46a657291fba965e355d11ab3b6965a7b0e5
  )
  set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)
endif()
include(GoogleTest)

# bqs_add_unit_test(<name>)
#   Builds unit/<name>.cpp with GoogleTest's main(), links sampler_core and the
#   analytical code, and registers every TEST with CTest under the label "unit".
#   Each test program runs in its own directory (unit/work/<name>), and its tests
#   never run at the same time as each other, because they write scratch files.
#
#   Known issues: a TEST in the suite "KnownIssue" states the behaviour we expect
#   where the code does something else. It is reported, not fixed; it gets the
#   label "quarantine" instead of "unit", so CI shows it without blocking on it.
#   When the problem is fixed, rename the suite and the test joins the others.
function(bqs_add_unit_test name)
  add_executable(${name} unit/${name}.cpp)
  target_link_libraries(${name} PRIVATE GTest::gtest_main ana_core)
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/unit)
  target_compile_definitions(${name} PRIVATE
    BQS_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
    BQS_PARTICLIZER="$<TARGET_FILE:particlizer>"
    BQS_ANA="$<TARGET_FILE:ana>")
  add_dependencies(${name} particlizer ana)
  set(_workdir ${CMAKE_CURRENT_BINARY_DIR}/unit/work/${name})
  file(MAKE_DIRECTORY ${_workdir})
  set(_common DISCOVERY_TIMEOUT 120 WORKING_DIRECTORY ${_workdir} DISCOVERY_MODE PRE_TEST)
  set(_properties RESOURCE_LOCK ${name}_workdir TIMEOUT 600)
  gtest_discover_tests(${name} ${_common} TEST_FILTER "-KnownIssue.*"
                       PROPERTIES LABELS unit ${_properties})
  gtest_discover_tests(${name} ${_common} TEST_FILTER "KnownIssue.*"
                       PROPERTIES LABELS quarantine ${_properties})
endfunction()

bqs_add_unit_test(settings_test)
bqs_add_unit_test(tables_test)
bqs_add_unit_test(integrator_test)
bqs_add_unit_test(particle_system_test)
bqs_add_unit_test(surface_test)
bqs_add_unit_test(lrf_test)
bqs_add_unit_test(deltaf_test)
bqs_add_unit_test(analytical_test)
bqs_add_unit_test(sampler_test)
bqs_add_unit_test(cli_test)

# ---------------------------------------------------------------
# pytest on tests/python (skipped, with a message, without Python or pytest).
# The Python that comes first on the PATH is used; override with
# -DPython3_EXECUTABLE=/path/to/python.
# ---------------------------------------------------------------
set(Python3_FIND_STRATEGY LOCATION)
set(Python3_FIND_VIRTUALENV STANDARD)
set(Python3_FIND_UNVERSIONED_NAMES FIRST)
find_package(Python3 COMPONENTS Interpreter)
if(NOT Python3_FOUND)
  message(STATUS "Python 3 not found: the Python tests are not registered")
  return()
endif()
execute_process(
  COMMAND ${Python3_EXECUTABLE} -c "import pytest"
  RESULT_VARIABLE _pytest_missing OUTPUT_QUIET ERROR_QUIET
)
if(_pytest_missing)
  message(STATUS "pytest not found for ${Python3_EXECUTABLE}: the Python tests are not registered")
else()
  add_test(
    NAME python_tests
    COMMAND ${Python3_EXECUTABLE} -m pytest ${CMAKE_CURRENT_SOURCE_DIR}/python -q -p no:cacheprovider
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  )
  set_tests_properties(python_tests PROPERTIES LABELS python TIMEOUT 600
                       ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
endif()
