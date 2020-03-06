if(ENABLE_64BIT_INTEGERS)
  message(FATAL_ERROR "OpenRSP does not support 64bit integers (ENABLE_64BIT_INTEGERS and ENABLE_OPENRSP cannot be both ON)")
endif()

# OpenRSP wrapper sources
list(APPEND _srcs
  ls_openrsp_perturbations.F90
  interface_nuclear.F90
  rsp_nucpot.F90
  ls_openrsp_callback.F90
  ls_openrsp_wrapper.F90
  )
if(ENABLE_FRAME)
  list(APPEND _srcs
    ls_openrsp_frame_callback.F90
    )
endif()

# Wrapper of OpenRSP library
add_library(ls_openrsp_wrapper
  OBJECT
    "${_srcs}"
  )

# Enable OpenRSP debug mode in case of debug build type
if(cmake_build_type_tolower STREQUAL "debug")
  set(OPENRSP_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -DOPENRSP_DEBUG")
  set(OPENRSP_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -DOPENRSP_DEBUG")
  set(OPENRSP_C_FLAGS "${CMAKE_C_FLAGS} -DOPENRSP_DEBUG")
  set(OPENRSP_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -DOPENRSP_DEBUG")
endif()

option(ENABLE_XCINT "Enable XCint interface and library" ON)
if(ENABLE_XCINT)
  #Bin Gao: add definition of ENABLE_XCINT so that subroutines related to
  #XCint and XCFun will not be compiled in wrapper and callback
  add_definitions(-DENABLE_XCINT)

  include(FetchContent)

  set(_xcint_sha "d0f8a6799449c3dfa02f983e631f0b9c58fa00cd")
  FetchContent_Declare(xcint_sources
    QUIET
    URL
      https://github.com/dftlibs/xcint/archive/${_xcint_sha}.tar.gz
    )

  FetchContent_GetProperties(xcint_sources)

  set(ENABLE_XCINT_UNIT_TESTS FALSE CACHE BOOL "")

  if(NOT xcint_sources_POPULATED)
    FetchContent_Populate(xcint_sources)

    add_subdirectory(
      ${xcint_sources_SOURCE_DIR}
      ${xcint_sources_BINARY_DIR}
      )
  endif()

  add_library(
    lsdalton_xcint_interface
    lsdalton_xcint_interface.F90
    )

  target_compile_options(
    lsdalton_xcint_interface
    PRIVATE
      "${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
    )

  target_link_libraries(
    lsdalton_xcint_interface
    PRIVATE
      xcint_fortran
      xcint
      lsutil
    )

  target_include_directories(
    lsdalton_xcint_interface
    PRIVATE
      ${PROJECT_BINARY_DIR}/src/openrsp/xcint_sources-build/modules/
    )

  target_link_libraries(
    ls_openrsp_wrapper
    PRIVATE
      lsdalton_xcint_interface
    )
endif()


# Because QcMatrix library generates a header file in its build directory,
# and OpenRSP needs this header file and other header files in the
# source repository of QcMatrix library, and the macro add_external()
# does not use the command LIST_SEPARATOR to separate items, we
# respectively send these two header file directories by defining
# QCMATRIX_HEADER_DIR and PARENT_INCLUDE_DIR
#
# Therefore, the macro add_external() eases the adding of external
# projects, but it has less functionalities than directly using
# the CMake function ExternalProject_Add()
#
# See OpenRSP library documentation for the meanings of the following
# CMake arguments
set(ExternalProjectCMakeArgs
    -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
    -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
    -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
    -DCMAKE_Fortran_FLAGS=${OPENRSP_Fortran_FLAGS}
    -DCMAKE_Fortran_FLAGS_DEBUG=${OPENRSP_Fortran_FLAGS_DEBUG}
    -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
    -DCMAKE_C_FLAGS=${OPENRSP_C_FLAGS}
    -DCMAKE_C_FLAGS_DEBUG=${OPENRSP_C_FLAGS_DEBUG}
    -DOPENRSP_USER_CONTEXT=ON
    -DOPENRSP_ZERO_BASED=OFF
    -DOPENRSP_BUILD_WEB=OFF
    -DOPENRSP_TEST_EXECUTABLE=OFF
    -DOPENRSP_FORTRAN_API=ON
    -DQCMATRIX_HEADER_DIR=${PROJECT_SOURCE_DIR}/external/qcmatrix/include
    -DQCMATRIX_MODULE_DIR=${CMAKE_Fortran_MODULE_DIRECTORY}
    -DQCMATRIX_LIB=${LS_QCMATRIX_LIBS}
    -DPARENT_INCLUDE_DIR=${PROJECT_BINARY_DIR}/external/qcmatrix-build
    #-DPARENT_MODULE_DIR=${CMAKE_Fortran_MODULE_DIRECTORY}
   )
add_external(openrsp)

unset(ExternalProjectCMakeArgs)

set(OPENRSP_HEADER_DIR
    ${PROJECT_BINARY_DIR}/external/openrsp/include)
# Because we use the same name (libopenrsp.a) as that of ls-openrsp submodule,
# we therefore install OpenRSP into another directory external/openrsp/lib
set(OPENRSP_LIB_DIR
    ${PROJECT_BINARY_DIR}/external/openrsp/lib)

target_include_directories(ls_openrsp_wrapper
  PUBLIC
    ${OPENRSP_HEADER_DIR}
  )

target_compile_options(ls_openrsp_wrapper
  PRIVATE
    "${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(ls_openrsp_wrapper
  PUBLIC
    ${OPENRSP_LIB_DIR}/libopenrsp.a
    ls_qcmatrix_wrapper
    LSint
    responsesolver
  )

target_link_libraries(lsdalton
  PUBLIC
    ls_openrsp_wrapper
  )

add_dependencies(openrsp qcmatrix)
add_dependencies(ls_openrsp_wrapper openrsp)
