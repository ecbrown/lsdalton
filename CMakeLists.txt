cmake_minimum_required(VERSION 3.5 FATAL_ERROR)

# set not CYGWIN_WIN32, to quench warning messages from CYGWIN cmake
# will do no harm if not CYGWIN
set(CMAKE_LEGACY_CYGWIN_WIN32 0)

# set project name and languanges that are involved
project(DALTON Fortran C CXX)

# do not rebuild if rules (compiler flags) change
set(CMAKE_SKIP_RULE_DEPENDENCY TRUE)

# To link with fortran not c++
set(CMAKE_CXX_LINKER_PREFERENCE_PROPAGATES FALSE)

# these are paths that CMake will search for cmake
# module files that end with .cmake
set(CMAKE_MODULE_PATH
    ${CMAKE_MODULE_PATH}
    ${CMAKE_SOURCE_DIR}/cmake/binary-info
    ${CMAKE_SOURCE_DIR}/cmake/compilers
    ${CMAKE_SOURCE_DIR}/cmake/math
    ${CMAKE_SOURCE_DIR}/cmake/mpi
    ${CMAKE_SOURCE_DIR}/cmake/fortran-standard
    ${CMAKE_SOURCE_DIR}/cmake
    ${CMAKE_BINARY_DIR}
    )

option(ENABLE_64BIT_INTEGERS   "Enable 64-bit integers"                           OFF)
option(ENABLE_GPU              "Enable GPU acceleration"                          OFF)
option(ENABLE_OPENACC          "Enable OpenACC GPU acceleration"                  OFF)
option(ENABLE_CUDA             "Enable CUDA GPU acceleration"                     OFF)
option(ENABLE_CUBLAS           "Enable the CUBLAS GPU library"                    OFF)
option(ENABLE_COLLAPSE         "Enable COLLAPSE clause for reorderings"           OFF)
option(ENABLE_BOUNDS_CHECK     "Enable bounds check"                              OFF)
option(ENABLE_CODE_COVERAGE    "Enable code coverage"                             OFF)
option(ENABLE_MPI              "Enable MPI parallelization"                       OFF)
option(USE_MPIF_H              "Use mpif.h for MPI binding"                       OFF)
option(ENABLE_OMP              "Enable OpenMP parallelization"                    OFF)
option(ENABLE_LSLIB            "Enable liblsdalton for external linking"          OFF)
option(ENABLE_STATIC_LINKING   "Enable static libraries linking"                  OFF)
option(ENABLE_GEN1INT          "Enable Gen1Int library"                           OFF)
set(ENABLE_FRAME OFF)
option(ENABLE_PCMSOLVER        "Enable PCMSolver library"                         OFF)
option(ENABLE_PYTHON_INTERFACE "Enable Python interface through CFFI"             OFF)
option(ALWAYS_RESET_EXTERNAL   "Always remove builds stamps of external projects" ON)
option(ENABLE_CSR              "Enable MKL compressed sparse row"                 OFF)
option(ENABLE_SCALAPACK        "Enable SCALAPACK"                                 OFF)
option(ENABLE_SCALASCA         "Enable scalasca profiler mode"                    OFF)
option(ENABLE_TIMINGS          "Enable TIMINGS"                                   OFF)
option(ENABLE_XCFUN            "Enable XCFUN"                                     ON)
option(ENABLE_CRAY_WRAPPERS    "Enable cray wrappers for BLAS/LAPACK and MPI"     OFF)
option(ENABLE_LSEEK            "Enable lseek"                                     OFF)
option(ENABLE_DEBUGPBC         "Enable DEBUG_PBC"                                 OFF)
option(ENABLE_VPOTDAMP         "Enable VPOTDAMP library"                          OFF)
option(ENABLE_RSP              "Enable Response code in LSDALTON"                 ON)
option(ENABLE_QMMM_CUDA        "Enable QMMM CUDA library"                         OFF) # radovan: untested
option(ENABLE_CHEMSHELL        "Compile for ChemShell"                            OFF)
option(ENABLE_QCMATRIX         "Enable QcMatrix library"                          OFF)
option(ENABLE_OPENRSP          "Enable OpenRSP library (need QcMatrix library)"   OFF)
option(ENABLE_BUILTIN_BLAS     "Enable builtin BLAS implementation (slow)"        OFF)
option(ENABLE_AUTO_BLAS        "Enable CMake to autodetect BLAS"                  ON)
option(ENABLE_BUILTIN_LAPACK   "Enable builtin LAPACK implementation (slow)"      OFF)
option(ENABLE_AUTO_LAPACK      "Enable CMake to autodetect LAPACK"                ON)
option(ENABLE_DEC              "Enable Divide-Expand-Consolidate module"          OFF)
option(FORCE_DEC               "Force Enable Divide-Expand-Consolidate module"    OFF)
option(ENABLE_LARGE_TEST       "Enable Large-scale (long) test cases"             OFF)
option(ENABLE_DEVELOPER        "Enable Developer test cases and features"         OFF)
#external dependent option
option(ENABLE_TENSORS "Enable parallel distributed tensors" OFF)
if(ENABLE_OPENRSP)
  message(WARNING "The version of OpenRSP included in this release of LSDalton is a limited version - please consult the manual section about OpenRSP for more details.")
endif()

# Patrick Ettenhuber:
# set tensors on if dec is enabled. Again, This should be done with 
# cmake_dependent_option(ENABLE_TENSORS "Use ScaTeLib" ON "ENABLE_DEC" OFF)
if( ENABLE_DEC )
   set(ENABLE_TENSORS ON)
else()
   if(ENABLE_MPI)
      if( NOT ENABLE_MPI3_FEATURES )
         set(ENABLE_TENSORS OFF)
	 message("-- TENSORS (ScaTeLib) deactivated due to missing MPI3 features")
      endif()
   endif()
   if( NOT PTR_RESHAPE_WORKS )
      set(ENABLE_TENSORS OFF)
      message("-- TENSORS (ScaTeLib) deactivated due to missing POINTER RESHAPE features")
   endif()
endif()

# Gen1Int interface, OpenRSP and FraME need QcMatrix library
if(ENABLE_GEN1INT OR ENABLE_OPENRSP OR ENABLE_FRAME)
    set(ENABLE_QCMATRIX ON)
endif()

if(ENABLE_CHEMSHELL)
    set(ENABLE_PCMSOLVER OFF) #Chemshell does not use pcm
    set(ENABLE_DEC OFF)       #Chemshell does not use dec
endif()

if ( ENABLE_PYTHON_INTERFACE ) 
   if ( NOT ENABLE_LSLIB )
       # needed to actually change a cache variable (any option from the list above)
       set(ENABLE_LSLIB ON CACHE BOOL "" FORCE)
       message("-- Turn on LSlib, required for the Python interface")
   endif()
endif()

set(EXTERNAL_LIBS)

include(BinaryInfo)

# set module path (for .mod files)
set(CMAKE_Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/modules)
include_directories(${PROJECT_BINARY_DIR}/modules)

# set library path (for liblsdalton.a files)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY
    ${PROJECT_BINARY_DIR}/lib
    )

# define LSDalton library
add_library(lsdalton STATIC "")
add_dependencies(lsdalton generate_binary_info)

include(GNUInstallDirs)
include(ConfigVersion)
include(SourcesLSDALTON)
include(ConfigArchitecture)
include(ConfigCompilerFlags)
include(CheckFortranStandardCompatibility)
include(ConfigExternal)
include(ConfigOMP)

# math detection
set(BLAS_LANG "Fortran")
set(LAPACK_LANG "Fortran")
set(MKL_COMPILER_BINDINGS ${CMAKE_Fortran_COMPILER_ID})
include(ConfigMath)

include(ConfigExplicitLibs)
include(ConfigMPI)

# Patrick Ettenhuber:
# at this point we can check whether to actvate DEC or not. This should be done with 
# cmake_dependent_option(ENABLE_DEC "Enable the Divide-Expand-Consolidate CC" ON "ENABLE_MPI3_FEATURES;PTR_RESHAPE_WORKS" OFF)
# but the keyword is not known (on my computer) even though it is documented here: https://cmake.org/cmake/help/v3.0/module/CMakeDependentOption.html
if( ENABLE_DEC )
   if(ENABLE_MPI)
      if( NOT ENABLE_MPI3_FEATURES )
         set(ENABLE_DEC OFF)
	 message("-- DEC deactivated due to missing MPI3 features")
      endif()
   endif()
   if( NOT PTR_RESHAPE_WORKS )
      set(ENABLE_DEC OFF)
      message("-- DEC deactivated due to missing POINTER RESHAPE features")
   endif()
endif()
if( FORCE_DEC )
   set(ENABLE_DEC ON)
   message("-- DEC enforced due to FORCE_DEC")
endif()

include(ConfigSafeGuards)
include(GenericMacros)
include(mergestaticlibs)

# set code coverage
if(ENABLE_CODE_COVERAGE)
    set(EXTERNAL_LIBS ${EXTERNAL_LIBS} gcov)
endif()

if(ENABLE_GPU)
    message(STATUS "Enabling GPU acceleration (OpenACC/CUDA).")
    message(STATUS "If your compiler does not support OpenACC, this *will* fail.")
    if(NOT ENABLE_CRAY_WRAPPERS AND NOT ENABLE_CUBLAS)
        set(ENABLE_GPU OFF CACHE BOOL "Enable GPU acceleration" FORCE)
        set(ENABLE_OPENACC OFF CACHE BOOL "Enable OpenACC GPU acceleration" FORCE)
        set(ENABLE_CUDA OFF CACHE BOOL "Enable CUDA GPU acceleration" FORCE)
        message(STATUS "No GPU math library found, so GPU acceleration is disabled!")
        message(STATUS "GPU acceleration currently only works in combination with:")
        message(STATUS "'--cray' (Libsci_acc) OR '--cublas' (CUBLAS)")
    endif()
endif()

include_directories(
    ${CMAKE_SOURCE_DIR}/src/dft
    ${CMAKE_SOURCE_DIR}/src/geomopt
    ${CMAKE_Fortran_MODULE_DIRECTORY}
    ${PROJECT_BINARY_DIR}
    )

# set definitions
include(Definitions)
# PCMSolver configuration
include(pcmsolver)

# Python interface
include(python_interface)

# forward CPP directly to the code
set(CPP)
if(NOT "${CPP}" STREQUAL "")
    add_definitions(${CPP})
endif()

# configure INSTALL_WRKMEM and INSTALL_MMWORK
include(ConfigWORKMEM)

set(opt_lsdalton "1") #TRUE, ie. lsdalton
configure_script(
    ${CMAKE_SOURCE_DIR}/dalton.in
    ${CMAKE_BINARY_DIR}/lsdalton
    )
configure_script(
    ${CMAKE_SOURCE_DIR}/dalton_config.in
    ${CMAKE_BINARY_DIR}/dalton_config.h
    )

# if BLAS and/or LAPACK not found, add own sources to the list of
# sources to compile
if(USE_BUILTIN_BLAS)
    set(LSDALTON_FIXED_FORTRAN_SOURCES
        ${LSDALTON_FIXED_FORTRAN_SOURCES}
        ${LSDALTON_OWN_BLAS_SOURCES}
        )
endif()
if(USE_BUILTIN_LAPACK)
    set(LSDALTON_FIXED_FORTRAN_SOURCES
        ${LSDALTON_FIXED_FORTRAN_SOURCES}
        ${LSDALTON_OWN_LAPACK_SOURCES}
        )
endif()

include(LibsLSDALTON)

include(ConfigTesting)

# copy basis/ to build directory
execute_process(COMMAND cp -r ${CMAKE_SOURCE_DIR}/basis ${CMAKE_BINARY_DIR})

# copy test scripts to build/test
# FIXME this will not work on windows
execute_process(COMMAND mkdir -p ${CMAKE_BINARY_DIR}/test)
execute_process(COMMAND cp -r ${CMAKE_SOURCE_DIR}/test/runtest ${CMAKE_BINARY_DIR}/test)
execute_process(COMMAND cp ${CMAKE_SOURCE_DIR}/test/runtest_config.py ${CMAKE_BINARY_DIR}/test)
execute_process(COMMAND cp ${CMAKE_SOURCE_DIR}/test/runtest_lsdalton.py ${CMAKE_BINARY_DIR}/test)
execute_process(COMMAND cp ${CMAKE_SOURCE_DIR}/test/runtest_v1.py ${CMAKE_BINARY_DIR}/test)

# this controlls "make install" target
include(ConfigMakeInstall)

# this controlls "make release" target
include(ConfigMakeRelease)

# give information about system, compiler flags, and size of static allocations
set(STATIC_MEM_INFO_BINARIES lsdalton)
include(ConfigInfo)

