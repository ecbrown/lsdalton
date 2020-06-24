if(ENABLE_64BIT_INTEGERS)
  message(FATAL_ERROR "OpenRSP does not support 64bit integers (ENABLE_64BIT_INTEGERS and ENABLE_OPENRSP cannot be both ON)")
endif()

# Wrapper of OpenRSP library
add_library(ls_openrsp_wrapper
  OBJECT
    ls_openrsp_perturbations.F90
    interface_nuclear.F90
    rsp_nucpot.F90
    ls_openrsp_callback.F90
    ls_openrsp_wrapper.F90
  )

target_compile_options(ls_openrsp_wrapper
  PRIVATE
    "${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

option(ENABLE_XCINT "Enable XCint interface and library" ON)
if(ENABLE_XCINT)
  include(FetchContent)

  set(_xcint_sha256
    "5aade22cab60ceda2de8f6f02d0857c26cf034fd"
    )
  FetchContent_Declare(xcint_sources
    QUIET
    URL
      https://github.com/dftlibs/xcint/archive/${_xcint_sha256}.tar.gz
    )

  FetchContent_GetProperties(xcint_sources)

  set(ENABLE_XCINT_UNIT_TESTS FALSE CACHE BOOL "")
  set(ENABLE_FC_SUPPORT FALSE CACHE BOOL "")
  set(ENABLE_OPENMP ${ENABLE_OMP} CACHE BOOL "")

  if(NOT xcint_sources_POPULATED)
    FetchContent_Populate(xcint_sources)

    add_subdirectory(
      ${xcint_sources_SOURCE_DIR}
      ${xcint_sources_BINARY_DIR}
      )
  endif()

  target_sources(ls_openrsp_wrapper
    PRIVATE
      lsdalton_xcint_interface.F90
      ${xcint_sources_SOURCE_DIR}/api/xcint.f90
    )

  #Bin Gao: add definition of ENABLE_XCINT so that subroutines related to
  #XCint and XCFun will not be compiled in wrapper and callback
  target_compile_definitions(ls_openrsp_wrapper
    PUBLIC
      ENABLE_XCINT
    )

  target_link_libraries(ls_openrsp_wrapper
    PRIVATE
      xcfun_host
      xcint
      lsutil
    )
endif()

message(STATUS "Fetching and building OpenRSP")
set(_openrsp_sha256 "8d7b3d25dfa61b68134bce4a868f3ec38720d279")
include(FetchContent)
FetchContent_Declare(openrsp_sources
  QUIET
  URL
    https://github.com/openrsp/openrsp/archive/${_openrsp_sha256}.tar.gz
  )

FetchContent_GetProperties(openrsp_sources)

set(OPENRSP_USER_CONTEXT ON CACHE BOOL "")
set(OPENRSP_ZERO_BASED OFF CACHE BOOL "")
set(OPENRSP_BUILD_WEB OFF CACHE BOOL "")
set(OPENRSP_TEST_EXECUTABLE OFF CACHE BOOL "")
set(OPENRSP_FORTRAN_API ON CACHE BOOL "")
set(QCMATRIX_HEADER_DIR ${PROJECT_BINARY_DIR}/_deps/qcmatrix_sources-src/include CACHE PATH "")
set(PARENT_INCLUDE_DIR ${PROJECT_BINARY_DIR}/_deps/qcmatrix_sources-build CACHE PATH "")

if(NOT openrsp_sources_POPULATED)
  FetchContent_Populate(openrsp_sources)

  add_subdirectory(
    ${openrsp_sources_SOURCE_DIR}
    ${openrsp_sources_BINARY_DIR}
    )
endif()

target_compile_definitions(openrsp
  PRIVATE
    $<$<CONFIG:Debug>:OPENRSP_DEBUG>
  )

target_link_libraries(openrsp
  PUBLIC
    qcmatrix
  )

if(ENABLE_FRAME)
  target_sources(ls_openrsp_wrapper
    PRIVATE
      ls_openrsp_frame_callback.F90
    )
endif()

# If OpenRSP interface needs to call the subroutine rsp_eq_sol_empty() in
# src/linears/rsp_equations.F90
#target_sources(ls_openrsp_wrapper
#  PRIVATE
#    ${PROJECT_SOURCE_DIR}/src/linears/rsp_equations.F90
#  )

target_link_libraries(ls_openrsp_wrapper
  PUBLIC
    openrsp
    ls_qcmatrix_wrapper
    LSint
    responsesolver
  )

target_link_libraries(lsdalton
  PUBLIC
    ls_openrsp_wrapper
  )
