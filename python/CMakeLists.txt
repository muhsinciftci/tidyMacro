cmake_minimum_required(VERSION 3.18...3.30)
project(tidyMacro LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# SKBUILD_SABI_COMPONENT (set by scikit-build-core for wheel.py-api) enables the
# stable ABI build: one abi3 wheel per platform for every Python >= 3.12.
find_package(Python 3.10 COMPONENTS Interpreter Development.Module
             ${SKBUILD_SABI_COMPONENT} REQUIRED)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
find_package(nanobind CONFIG REQUIRED)
# Armadillo is used header-only, linked straight to BLAS/LAPACK, as the R
# package does through RcppArmadillo. This keeps the wheels small: no
# libarmadillo, ARPACK, SuperLU or HDF5 to bundle. On macOS CMake finds
# Apple's Accelerate framework; on Linux OpenBLAS (or the reference BLAS).
# Set ARMADILLO_INCLUDE_DIR if the headers are not found automatically.
find_path(ARMADILLO_INCLUDE_DIR armadillo
  HINTS ENV ARMADILLO_ROOT ENV HOMEBREW_PREFIX
  PATH_SUFFIXES include)
# Fallback for machines with R but no system Armadillo: RcppArmadillo ships
# the same headers (newer releases keep them under current/ or legacy/).
if(NOT ARMADILLO_INCLUDE_DIR)
  find_program(RSCRIPT_EXECUTABLE Rscript)
  if(RSCRIPT_EXECUTABLE)
    execute_process(
      COMMAND "${RSCRIPT_EXECUTABLE}" -e "cat(system.file('include', package = 'RcppArmadillo'))"
      OUTPUT_VARIABLE _rcpparma_inc OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_rcpparma_inc)
      find_path(ARMADILLO_INCLUDE_DIR armadillo_bits/config.hpp
        PATHS "${_rcpparma_inc}/current" "${_rcpparma_inc}"
        NO_DEFAULT_PATH)
      if(ARMADILLO_INCLUDE_DIR)
        message(STATUS "Using Armadillo headers from RcppArmadillo: ${ARMADILLO_INCLUDE_DIR}")
      endif()
    endif()
  endif()
endif()
if(NOT ARMADILLO_INCLUDE_DIR)
  message(FATAL_ERROR "Armadillo headers not found (brew install armadillo / "
                      "apt install libarmadillo-dev / dnf install armadillo-devel), "
                      "or set ARMADILLO_INCLUDE_DIR.")
endif()
set(ARMADILLO_INCLUDE_DIRS ${ARMADILLO_INCLUDE_DIR})
find_package(LAPACK REQUIRED)   # also finds BLAS
# AppleClang has no bundled OpenMP runtime; point CMake at Homebrew's libomp
# (or the one R's macOS toolchain installs) when it is there. An OpenMP_ROOT
# given as a CMake or environment variable wins (the wheels use their own
# libomp, see ci/build_libomp.sh).
if(APPLE AND NOT DEFINED OpenMP_ROOT AND NOT DEFINED ENV{OpenMP_ROOT})
  foreach(_omp /opt/homebrew/opt/libomp /usr/local/opt/libomp)
    if(EXISTS "${_omp}/include/omp.h")
      set(OpenMP_ROOT "${_omp}")
      break()
    endif()
  endforeach()
endif()
find_package(OpenMP)   # optional: without it the horizon loops run serially

# ---------------------------------------------------------------------------
# The shared C++ core lives in the R package's src/ folder (one source, two
# builds). Only files that are free of Rcpp / the R API belong in this list:
# they include "tm_platform.h" instead of <RcppArmadillo.h>.
# ---------------------------------------------------------------------------
set(TM_SRC ${CMAKE_CURRENT_SOURCE_DIR}/../src)
set(TM_CORE_SOURCES
  ${TM_SRC}/fLagMakerMatrix_core.cpp
  ${TM_SRC}/fVAR_core.cpp
  ${TM_SRC}/fWoldIRF_core.cpp
  ${TM_SRC}/fCholeskyIRF_core.cpp
  ${TM_SRC}/fFEVDChol_core.cpp
  ${TM_SRC}/fLP_core.cpp
  ${TM_SRC}/se_newey_west.cpp
  ${TM_SRC}/fCompanionMatrix_core.cpp
  ${TM_SRC}/fCheckStability_core.cpp
  ${TM_SRC}/fRemoveBias.cpp
  ${TM_SRC}/fGetBands_core.cpp
  ${TM_SRC}/fBootstrapVAR_core.cpp
  ${TM_SRC}/fBootstrapChol_core.cpp
  ${TM_SRC}/fBQIRF_core.cpp
  ${TM_SRC}/fMaxIRF_core.cpp
  ${TM_SRC}/fUhligMaxShare_core.cpp
  ${TM_SRC}/fUhligIRF_core.cpp
  ${TM_SRC}/fBootstrapBQ_core.cpp
  ${TM_SRC}/fBootstrapMax_core.cpp
  ${TM_SRC}/fBootstrapUhlig_core.cpp
  ${TM_SRC}/fOLS_core.cpp
  ${TM_SRC}/fGetShock_core.cpp
  ${TM_SRC}/fPolyConvolve_core.cpp
  ${TM_SRC}/fSpectralFEVD_core.cpp
  ${TM_SRC}/fGenerateVARData_core.cpp
  ${TM_SRC}/fAICBIC_core.cpp
  ${TM_SRC}/fVARX_core.cpp
  ${TM_SRC}/fHistDec_core.cpp
  ${TM_SRC}/fMBBVAR_core.cpp
  ${TM_SRC}/fBootstrapIVMBB_core.cpp
  ${TM_SRC}/fFEVDIV_core.cpp
  ${TM_SRC}/fHDIV_core.cpp
  ${TM_SRC}/fMSW_core.cpp
  ${TM_SRC}/fRecoverBIV_core.cpp
  ${TM_SRC}/fRecoverBIVMulti_core.cpp
  ${TM_SRC}/fBootstrapIVInvertible_core.cpp
  ${TM_SRC}/fBootstrapIVRecover_core.cpp
  ${TM_SRC}/fGenerateQ_core.cpp
  ${TM_SRC}/fCheckRestrictions_core.cpp
  ${TM_SRC}/fVARPosterior_core.cpp
  ${TM_SRC}/fCheckNarrative_core.cpp
  ${TM_SRC}/fSignRestrictions_core.cpp
  ${TM_SRC}/fSR_core.cpp
  ${TM_SRC}/se_cluster.cpp
  ${TM_SRC}/fLPIV_core.cpp
  ${TM_SRC}/fNLLP_core.cpp
  ${TM_SRC}/fLPPanel_core.cpp
  ${TM_SRC}/fLPDID_core.cpp
  ${TM_SRC}/fHDShock_core.cpp
  ${TM_SRC}/fHeteroIRF_core.cpp
  ${TM_SRC}/fHeteroCV_core.cpp
  ${TM_SRC}/fTestHeteroCV_core.cpp
  ${TM_SRC}/fTestHeteroRank_core.cpp
)

nanobind_add_module(_core STABLE_ABI NB_STATIC
  src/tidyMacro/_core.cpp
  ${TM_CORE_SOURCES})
target_include_directories(_core PRIVATE ${TM_SRC} ${ARMADILLO_INCLUDE_DIRS})
target_compile_definitions(_core PRIVATE TIDYMACRO_STANDALONE ARMA_DONT_PRINT_WARNINGS
  ARMA_DONT_USE_WRAPPER ARMA_USE_LAPACK ARMA_USE_BLAS
  ARMA_DONT_USE_ARPACK ARMA_DONT_USE_SUPERLU ARMA_DONT_USE_HDF5)
target_link_libraries(_core PRIVATE LAPACK::LAPACK)
if(OpenMP_CXX_FOUND)
  target_link_libraries(_core PRIVATE OpenMP::OpenMP_CXX)
endif()

install(TARGETS _core LIBRARY DESTINATION tidyMacro)
