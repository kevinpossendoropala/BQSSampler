cmake_minimum_required(VERSION 3.16)
project(particlizer LANGUAGES CXX)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Default to Release if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Default the install location to the active conda environment instead of
# /usr/local (which is normally not writable). An explicit
# -DCMAKE_INSTALL_PREFIX=... on the command line always takes precedence.
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT AND DEFINED ENV{CONDA_PREFIX})
    set(CMAKE_INSTALL_PREFIX "$ENV{CONDA_PREFIX}" CACHE PATH "Install prefix" FORCE)
    message(STATUS "CMAKE_INSTALL_PREFIX defaulted to active conda env: ${CMAKE_INSTALL_PREFIX}")
endif()

# OpenMP is optional; nothing in the core currently needs it (the hadron-gas
# table is produced offline by qvdw_table_generator).
find_package(OpenMP)

# Compiler optimizations for performance.
# NOTE: -ffast-math was intentionally removed. It implies -ffinite-math-only, which
# lets the compiler assume operands are never NaN/Inf and silently defeats the
# sampler's guards: the Bose denominators (exp(x)+sign<=0), the mass-shell sqrt, and
# the sin(theta)=sqrt(1-costheta^2) clamp. -funsafe-math-optimizations can also
# perturb the rejection-sampling weights. -fno-math-errno keeps math calls errno-free
# (most of the vectorization benefit) without breaking IEEE NaN/Inf handling.
#
# BQSSAMPLER_ARCH is the value given to -march. The default, native, tunes the build
# to the machine that compiles it; a binary that must run on other machines (CI,
# a cluster with mixed nodes) needs a common target such as x86-64-v3.
set(BQSSAMPLER_ARCH "native" CACHE STRING "Target CPU, passed to -march")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=${BQSSAMPLER_ARCH} -fno-math-errno -pipe -Wall -Wextra -pedantic")

# Link-time optimization via CMake's IPO machinery instead of a bare -flto in
# CMAKE_CXX_FLAGS. This makes CMake archive static libraries with the compiler's
# plugin-aware gcc-ar/gcc-ranlib, so LTO symbols are written to the archive index
# and the final link resolves them. A plugin-unaware `ar` (e.g. some conda
# binutils) otherwise produces an empty index -> "undefined reference" at link.
# BQSSAMPLER_LTO=OFF builds without it (coverage measurement needs that).
option(BQSSAMPLER_LTO "Link-time optimization, if the compiler supports it" ON)
if(BQSSAMPLER_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT ipo_supported OUTPUT ipo_error)
    if(ipo_supported)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    else()
        message(WARNING "IPO/LTO not supported, building without it: ${ipo_error}")
    endif()
endif()


include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# -----------------------------
# Core static library (everything except the CLI main)
# -----------------------------
set(CORE_SOURCES
    src/particle.cpp
    src/particle_system.cpp
    src/qvdw_table.cpp
    src/hadron_gas.cpp
    src/surface.cpp
    src/sampler.cpp
    src/numerical_integrator.cpp
    src/tables.cpp
    src/settings.cpp
)

add_library(sampler_core STATIC ${CORE_SOURCES})
add_library(BQSSampler::sampler_core ALIAS sampler_core)

target_include_directories(sampler_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/bqssampler>
)

target_link_libraries(sampler_core PUBLIC m)
if(OpenMP_CXX_FOUND)
    target_link_libraries(sampler_core PUBLIC OpenMP::OpenMP_CXX)
endif()

# -----------------------------
# CLI executable (unchanged behavior)
# -----------------------------
add_executable(particlizer src/main.cpp)

target_link_libraries(particlizer PRIVATE sampler_core)

# -----------------------------
# Install rules
# -----------------------------
install(TARGETS sampler_core
    EXPORT BQSSamplerTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(TARGETS particlizer
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

# Public headers
install(DIRECTORY include/
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/bqssampler
    FILES_MATCHING PATTERN "*.h"
)

# Data tables (assembled grad_coeffs.dat, not the .part_* splits)
install(DIRECTORY tables/
    DESTINATION ${CMAKE_INSTALL_DATADIR}/bqssampler/tables
    FILES_MATCHING PATTERN "*.dat" PATTERN "*.part_*" EXCLUDE
)

# Export targets so consumers can find_package(BQSSampler)
install(EXPORT BQSSamplerTargets
    FILE BQSSamplerTargets.cmake
    NAMESPACE BQSSampler::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/BQSSampler
)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/BQSSamplerConfigVersion.cmake"
    VERSION 1.0.0
    COMPATIBILITY SameMajorVersion
)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/BQSSamplerConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/BQSSamplerConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/BQSSampler
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/BQSSamplerConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/BQSSamplerConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/BQSSampler
)

# -----------------------------
# Tests (off by default): BQSSAMPLER_TESTING=ON also builds the analytical
# Cooper-Frye code (ana) and the delta-f table generator (build_df_coeff) against
# the same sampler_core, and registers the tests with CTest. See tests/README.md.
# -----------------------------
option(BQSSAMPLER_TESTING "Build the tests and register them with CTest" OFF)
if(BQSSAMPLER_TESTING)
    enable_testing()
    add_subdirectory(tests)
endif()
