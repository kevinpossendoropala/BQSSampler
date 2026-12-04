# qvdw_table_generator: standalone, links Thermal-FIST (GPLv3). The sampler itself
# never links FIST; it only reads the table this writes.
#
#   cmake -S qvdw_table_generator -B build_qvdw \
#         -DTHERMALFIST_SOURCE_DIR=/path/to/Thermal-FIST \
#         -DTHERMALFIST_BUILD_DIR=/path/to/Thermal-FIST-build   # has lib/libThermalFIST.a
#   cmake --build build_qvdw
#   ./build_qvdw/qvdw_table_generator qvdw_table_generator/config.dat
cmake_minimum_required(VERSION 3.16)
project(qvdw_table_generator LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(THERMALFIST_SOURCE_DIR "/u/kpala/git_repos/fist-sampler/Thermal-FIST" CACHE PATH "Thermal-FIST source tree (include/)")
set(THERMALFIST_BUILD_DIR  "/u/kpala/git_repos/fist-sampler/build"        CACHE PATH "Thermal-FIST build tree (lib/libThermalFIST.a, Thermal-FIST/include/ThermalFISTConfig.h)")

find_library(THERMALFIST_LIB NAMES ThermalFIST PATHS "${THERMALFIST_BUILD_DIR}/lib" NO_DEFAULT_PATH)
if(NOT THERMALFIST_LIB)
  message(FATAL_ERROR "libThermalFIST not found under ${THERMALFIST_BUILD_DIR}/lib; set THERMALFIST_BUILD_DIR")
endif()

set(PROJECT_ROOT "${CMAKE_CURRENT_LIST_DIR}/..")
add_executable(qvdw_table_generator
  main.cpp
  "${PROJECT_ROOT}/src/qvdw_table.cpp"
  "${PROJECT_ROOT}/src/settings.cpp")
target_include_directories(qvdw_table_generator PRIVATE
  "${PROJECT_ROOT}/include"
  "${THERMALFIST_SOURCE_DIR}/include"
  "${THERMALFIST_BUILD_DIR}/Thermal-FIST/include")
target_compile_options(qvdw_table_generator PRIVATE -O2 -Wall -Wextra)
target_link_libraries(qvdw_table_generator PRIVATE "${THERMALFIST_LIB}")

find_package(OpenMP)
if(OpenMP_CXX_FOUND)
  target_link_libraries(qvdw_table_generator PRIVATE OpenMP::OpenMP_CXX)
endif()
