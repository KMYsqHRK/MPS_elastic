cmake_minimum_required(VERSION 3.14)
project(mps_elastic VERSION 0.1.0 LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)
set(CMAKE_CXX_FLAGS_RELEASE "-O3")  # 最大最適化

# yaml-cpp 0.8.0 declares cmake_minimum_required < 3.5, which CMake >= 4.0 rejects
if(NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM)
  set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
endif()

# Built as the top-level project (standalone) or added by a parent project
# (e.g. a fluid-structure coupling repository using this repository as a submodule).
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(MPS_ELASTIC_IS_TOP_LEVEL ON)
else()
  set(MPS_ELASTIC_IS_TOP_LEVEL OFF)
endif()
option(MPS_ELASTIC_BUILD_EXECUTABLE "Build the standalone executable 'mps'" ${MPS_ELASTIC_IS_TOP_LEVEL})

# -------------------------------------------------------------------------
# library: all engine sources except main.cpp (symbols in namespace mps::elastic)
#   Parent projects link `mps_elastic` (alias `MPS_elastic::mps_elastic`) and include headers by path,
#   e.g. #include "MPS_elastic/src/mps.hpp" (header names overlap with other MPS engines).
# -------------------------------------------------------------------------
add_library(mps_elastic STATIC
  src/bucket.cpp
  src/loader.cpp
  src/mps.cpp
  src/particle.cpp
  src/particles_exporter.cpp
  src/refvalues.cpp
  src/saver.cpp
  src/simulation.cpp
  src/weight.cpp
  src/divergence_calculator.cpp
  src/torque_calculator.cpp
  src/strain_calculator.cpp
  src/gradient_calculator.cpp
  src/laplacian_calculator.cpp
  src/neighbor_searcher.cpp
  src/Hamiltonian.cpp
)
add_library(MPS_elastic::mps_elastic ALIAS mps_elastic)
target_include_directories(mps_elastic PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

# standalone executable
if(MPS_ELASTIC_BUILD_EXECUTABLE)
  add_executable(mps src/main.cpp)
  target_link_libraries(mps PRIVATE mps_elastic)
endif()

# ------------------
# ----- OpenMP -----
# ------------------
find_package(OpenMP 4.5) #original OpenMP5.0 is required
if(OpenMP_CXX_FOUND)
  target_link_libraries(mps_elastic PUBLIC OpenMP::OpenMP_CXX)
else()
  message(WARNING "OpenMP not found. It runs on single thread.")
endif()

# -----------------
# ----- Eigen -----
# -----------------
# A parent project may declare `eigen` first (FetchContent: the first declaration wins).
include(FetchContent)
FetchContent_Declare(
  eigen
  GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
  GIT_TAG 3.4.0
)
set(BUILD_TESTING OFF)
set(EIGEN_BUILD_TESTING OFF)
set(EIGEN_MPL2_ONLY ON)
set(EIGEN_BUILD_PKGCONFIG OFF)
set(EIGEN_BUILD_DOC OFF)
FetchContent_MakeAvailable(Eigen)
target_link_libraries(mps_elastic PUBLIC Eigen3::Eigen)


# --------------------
# ----- yaml-cpp -----
# --------------------
if(NOT TARGET yaml-cpp::yaml-cpp)
  FetchContent_Declare(
    yaml-cpp
    GIT_REPOSITORY https://github.com/jbeder/yaml-cpp.git
    GIT_TAG 0.8.0
  )
  FetchContent_GetProperties(yaml-cpp)
  if(NOT yaml-cpp_POPULATED)
    message(STATUS "Fetching yaml-cpp...")
    FetchContent_Populate(yaml-cpp)
    add_subdirectory(${yaml-cpp_SOURCE_DIR} ${yaml-cpp_BINARY_DIR})
  endif()
endif()
target_link_libraries(mps_elastic PRIVATE yaml-cpp::yaml-cpp)


# --------------------
# ----- argparse -----
# --------------------
if(MPS_ELASTIC_BUILD_EXECUTABLE)
  if(NOT TARGET argparse)
    FetchContent_Declare(
        argparse
        GIT_REPOSITORY https://github.com/p-ranav/argparse.git
        GIT_TAG v3.0
    )
    FetchContent_MakeAvailable(argparse)
  endif()
  target_link_libraries(mps PRIVATE argparse)
endif()
