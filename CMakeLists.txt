cmake_minimum_required(VERSION 3.14 FATAL_ERROR)

# set project name and languanges that are involved
project(LSDALTON LANGUAGES Fortran C CXX)

# The Python interpreter is needed to run tests with Radovan's runtest
# Further, it is required to get the (optional) Python interface working
# At least 3.6 required, since earlier versions reached end-of-life
find_package(Python 3.6 REQUIRED COMPONENTS Interpreter)

# these are paths that CMake will search for cmake
# module files that end with .cmake
list(APPEND CMAKE_MODULE_PATH
  ${PROJECT_SOURCE_DIR}/cmake
  )

option(ENABLE_CODE_COVERAGE "Enable code coverage"                             OFF)
option(ENABLE_GEN1INT       "Enable Gen1Int library"                           OFF)
option(ENABLE_FRAME         "Enable FraME library"                             OFF)
option(ENABLE_TIMINGS       "Enable TIMINGS"                                   OFF)
option(ENABLE_XCFUN         "Enable XCFUN"                                     ON)
option(ENABLE_LSEEK         "Enable lseek"                                     OFF)
option(ENABLE_DEBUGPBC      "Enable DEBUG_PBC"                                 OFF)
option(ENABLE_VPOTDAMP      "Enable VPOTDAMP library"                          OFF)
option(ENABLE_RSP           "Enable Response code in LSDALTON"                 ON)
option(ENABLE_QMMM_CUDA     "Enable QMMM CUDA library"                         OFF) # radovan: untested
option(ENABLE_QCMATRIX      "Enable QcMatrix library"                          OFF)
option(ENABLE_OPENRSP       "Enable OpenRSP library (need QcMatrix library)"   OFF)
option(ENABLE_LARGE_TEST    "Enable Large-scale (long) test cases"             OFF)
option(ENABLE_DEVELOPER     "Enable Developer test cases and features"         OFF)

if(ENABLE_OPENRSP)
  message(WARNING "The version of OpenRSP included in this release of LSDalton is a limited version - please consult the manual section about OpenRSP for more details.")
endif()
# Gen1Int interface, OpenRSP and FraME need QcMatrix library
if(ENABLE_GEN1INT OR ENABLE_OPENRSP OR ENABLE_FRAME)
  set(ENABLE_QCMATRIX ON CACHE BOOL "Enable QcMatrix library" FORCE)
endif()

include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/downloaded/autocmake_safeguards.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/downloaded/autocmake_default_build_paths.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/version.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/compiler_flags.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/scalasca.cmake)  # FIXME What's this?
set(EXTERNAL_LIBS) # Needed here because we shove math libraries in it...
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/math.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/gpu.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/explicit_libs.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/add_external.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/python_interface.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/mpi.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/omp.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/dec.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/pcmsolver.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/chemshell.cmake)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/downloaded/autocmake_src.cmake)

# configuration of dalton.in done in 2 steps to be able to set permissions
set(opt_lsdalton "1") #TRUE, ie. lsdalton
configure_file(
  dalton.in
  ${PROJECT_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/lsdalton
  @ONLY
  )
file(
  COPY
    ${PROJECT_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/lsdalton
  DESTINATION
    ${PROJECT_BINARY_DIR}
  FILE_PERMISSIONS
    OWNER_READ OWNER_WRITE OWNER_EXECUTE
    GROUP_READ GROUP_EXECUTE
    WORLD_READ WORLD_EXECUTE
  )
# install rules for lsdalton bash script
install(
  FILES
    ${PROJECT_BINARY_DIR}/lsdalton
  DESTINATION
    dalton
  PERMISSIONS
    OWNER_READ OWNER_WRITE OWNER_EXECUTE
    GROUP_READ GROUP_EXECUTE
    WORLD_READ WORLD_EXECUTE
  )

# copy basis/ to build directory
file(
  COPY ${PROJECT_SOURCE_DIR}/basis
  DESTINATION ${PROJECT_BINARY_DIR}
  )
# install rules for basis sets folder
install(
  DIRECTORY
    ${PROJECT_SOURCE_DIR}/basis
    ${PROJECT_SOURCE_DIR}/tools
  DESTINATION
    dalton
  )

# this controls "make release" target
include(ConfigMakeRelease)

# check the LSDALTON source with a python script
add_custom_command(
  OUTPUT ${PROJECT_BINARY_DIR}/check-source # this is just a dummy
  COMMAND ${CMAKE_COMMAND} -P ${PROJECT_SOURCE_DIR}/cmake/custom/CheckLSDALTON.cmake
  WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  )

add_custom_target(
  CheckLSDALTON
  ALL DEPENDS ${PROJECT_BINARY_DIR}/check-source
  )

# This one must come **last**
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/custom/testing.cmake)
