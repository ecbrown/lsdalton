# Backend for QcMatrix library
add_library(ls_qcmatrix_backend
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/qcmatrix_backend.F90
  )

target_link_libraries(ls_qcmatrix_backend
  PUBLIC
    lsutil
  )

message(STATUS "Fetching and building QcMatrix")
set(_qcmatrix_sha256 "77529cd2705e76ea5f5635a78b45f2eaf361ea4d")
include(FetchContent)
FetchContent_Declare(qcmatrix_sources
  QUIET
  URL
    https://gitlab.com/bingao/qcmatrix/-/archive/${_qcmatrix_sha256}/qcmatrix-${_qcmatrix_sha256}.tar.gz
  )

FetchContent_GetProperties(qcmatrix_sources)

set(QCMATRIX_64BIT_INTEGER ${ENABLE_64BIT_INTEGERS} CACHE BOOL "")
set(QCMATRIX_BLAS_64BIT ${ENABLE_64BIT_INTEGERS} CACHE BOOL "")
set(QCMATRIX_ZERO_BASED OFF CACHE BOOL "")
set(QCMATRIX_ROW_MAJOR OFF CACHE BOOL "")
set(QCMATRIX_SINGLE_PRECISION OFF CACHE BOOL "")
set(QCMATRIX_STORAGE_MODE OFF CACHE BOOL "")
set(QCMATRIX_ENABLE_VIEW ON CACHE BOOL "")
set(QCMATRIX_ENABLE_HDF5 OFF CACHE BOOL "")
set(QCMATRIX_3M_METHOD ON CACHE BOOL "")
set(QCMATRIX_STRASSEN_METHOD ON CACHE BOOL "")
set(QCMATRIX_AUTO_ERROR_EXIT ON CACHE BOOL "")
set(QCMATRIX_TEST_EXECUTABLE OFF CACHE BOOL "")
set(QCMATRIX_TEST_3M_METHOD OFF CACHE BOOL "")
set(LIB_QCMATRIX_NAME "qcmatrix" CACHE STRING "")
set(QCMATRIX_BUILD_ADAPTER ON CACHE BOOL "")
set(EXTERNAL_BLOCK_MATRIX OFF CACHE BOOL "")
set(EXTERNAL_COMPLEX_MATRIX OFF CACHE BOOL "")
set(QCMATRIX_ADAPTER_TYPE "F03" CACHE STRING "")
set(QCMATRIX_EXTERNAL_PATH ${CMAKE_Fortran_MODULE_DIRECTORY} CACHE PATH "")
set(QCMATRIX_EXTERNAL_LIBRARIES "None" CACHE STRING "")
set(LANG_F_MODULE "qcmatrix_backend" CACHE STRING "")
set(LANG_F_MATRIX "Matrixp" CACHE STRING "")
set(QCMATRIX_Fortran_API "F03" CACHE STRING "")
set(PARENT_MODULE_DIR ${CMAKE_Fortran_MODULE_DIRECTORY} CACHE PATH "")

if(NOT qcmatrix_sources_POPULATED)
  FetchContent_Populate(qcmatrix_sources)

  add_subdirectory(
    ${qcmatrix_sources_SOURCE_DIR}
    ${qcmatrix_sources_BINARY_DIR}
    )
endif()

target_link_libraries(qcmatrix
  PRIVATE
    ls_qcmatrix_backend
  )

# Wrapper of QcMatrix library
add_library(ls_qcmatrix_wrapper
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/ls_qcmatrix_wrapper.F90
  )

target_link_libraries(ls_qcmatrix_wrapper
  PUBLIC
    qcmatrix
    lsutil
    ls_qcmatrix_backend
  )

target_link_libraries(lsdalton
  PUBLIC
    ls_qcmatrix_wrapper
  )
