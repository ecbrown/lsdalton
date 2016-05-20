set(LSDALTON_EXTERNAL_LIBS)

if(ENABLE_SCALASCA)
    set(SCALASCA_INSTRUMENT ${CMAKE_Fortran_COMPILER})
    configure_script(
        ${CMAKE_SOURCE_DIR}/src/scalasca.in
        ${PROJECT_BINARY_DIR}/scalascaf90.sh
        )
    set(SCALASCA_INSTRUMENT ${CMAKE_C_COMPILER})
    configure_script(
        ${CMAKE_SOURCE_DIR}/src/scalasca.in
        ${PROJECT_BINARY_DIR}/scalascaCC.sh
        )
    set(SCALASCA_INSTRUMENT ${CMAKE_CXX_COMPILER})
    configure_script(
        ${CMAKE_SOURCE_DIR}/src/scalasca.in
        ${PROJECT_BINARY_DIR}/scalascaCXX.sh
        )
    unset(SCALASCA_INSTRUMENT)
    SET(CMAKE_Fortran_COMPILER "${PROJECT_BINARY_DIR}/scalascaf90.sh")
    SET(CMAKE_C_COMPILER "${PROJECT_BINARY_DIR}/scalascaCC.sh")
    SET(CMAKE_CXX_COMPILER "${PROJECT_BINARY_DIR}/scalascaCXX.sh")
endif()
if(ENABLE_VAMPIRTRACE)
#    set(VAMPIRTRACE_INSTRUMENT ${CMAKE_Fortran_COMPILER})
#    configure_script(
#        ${CMAKE_SOURCE_DIR}/src/vampirtrace.in
#        ${PROJECT_BINARY_DIR}/vampirtracef90.sh
#        )
#    set(VAMPIRTRACE_INSTRUMENT ${CMAKE_C_COMPILER})
#    configure_script(
#        ${CMAKE_SOURCE_DIR}/src/vampirtrace.in
#        ${PROJECT_BINARY_DIR}/vampirtraceCC.sh
#        )
#    set(VAMPIRTRACE_INSTRUMENT ${CMAKE_CXX_COMPILER})
#    configure_script(
#        ${CMAKE_SOURCE_DIR}/src/vampirtrace.in
#        ${PROJECT_BINARY_DIR}/vampirtraceCXX.sh
#        )
#    unset(VAMPIRTRACE_INSTRUMENT)
    SET(CMAKE_Fortran_COMPILER "vtfort")
    SET(CMAKE_C_COMPILER "vtcc")
    SET(CMAKE_CXX_COMPILER "vtc++")
endif()


add_library(
    lsutillib_precision
    ${LSUTIL_PRECISION_SOURCES}
    )

add_library(
    cuda_gpu_interfaces
    ${CUDA_GPU_INTERFACE_SOURCES}
    )

target_link_libraries(cuda_gpu_interfaces lsutillib_precision)

add_library(
    matrixmlib
    ${LSUTIL_MATRIXM_SOURCES}
    )

target_link_libraries(matrixmlib cuda_gpu_interfaces)

add_library(
    lsutillib_common1
    ${LSUTIL_COMMON_C_SOURCES}
    ${LSUTIL_TYPE_SOURCES}
    )

target_link_libraries(lsutillib_common1 matrixmlib)

add_library(
    lsutillib_common2
    ${LSUTIL_COMMON_SOURCES2}
    )

target_link_libraries(lsutillib_common2 lsutillib_common1)

add_library(
    lsutillib_common3
    ${LSUTIL_COMMON_SOURCES3}
    )

target_link_libraries(lsutillib_common3 lsutillib_common2)

add_library(
    lsutillib_common4
    ${LSUTIL_COMMON_SOURCES4}
    )

target_link_libraries(lsutillib_common4 lsutillib_common3)

add_library(
    lsutillib_common5
    ${LSUTIL_COMMON_SOURCES5}
    )

target_link_libraries(lsutillib_common5 lsutillib_common4)

add_library(
    lsutillib_common6
    ${LSUTIL_COMMON_SOURCES6}
    )

target_link_libraries(lsutillib_common6 lsutillib_common5)

add_library(
    lsutillib_common7
    ${LSUTIL_COMMON_SOURCES7}
    )

target_link_libraries(lsutillib_common7 lsutillib_common6)

add_library(
    lsutillib_common8
    ${LSUTIL_COMMON_SOURCES8}
    )

target_link_libraries(lsutillib_common8 lsutillib_common7)

add_library(
    matrixolib
    ${LSUTIL_MATRIXO_SOURCES}
    ${LSUTIL_MATRIXO_C_SOURCES}
    )

target_link_libraries(matrixolib lsutillib_common8)

add_library(
    matrixulib
    ${LSUTIL_MATRIXU_SOURCES}
    )

target_link_libraries(matrixulib matrixolib)

if(ENABLE_RSP)
    set(ExternalProjectCMakeArgs
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
        -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
        -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
        -DPARENT_MODULE_DIR=${PROJECT_BINARY_DIR}/modules
        )
    add_external(ls-matrix-defop)
    unset(ExternalProjectCMakeArgs)
    set(LSDALTON_EXTERNAL_LIBS
        ${PROJECT_BINARY_DIR}/external/lib/libmatrix-defop.a
        ${PROJECT_BINARY_DIR}/lib/libmatrixulib.a
        ${LSDALTON_EXTERNAL_LIBS}
        )

    add_dependencies(ls-matrix-defop matrixmlib)
    add_dependencies(ls-matrix-defop matrixolib)
    add_dependencies(ls-matrix-defop matrixulib)
endif()

add_library(
    pdpacklib
    ${LSDALTON_FIXED_FORTRAN_SOURCES}
    )
# Bin Gao: matrixulib needs subroutines in pdpacklib
target_link_libraries(matrixulib pdpacklib)


add_library(
    lsutiltypelib_common
    ${LSUTIL_TYPEOP_SOURCES}
    )
add_dependencies(lsutiltypelib_common lsutillib_common8)
add_dependencies(lsutiltypelib_common matrixulib)

target_link_libraries(lsutiltypelib_common pdpacklib)

add_library(
    lsutillib
    ${LSUTILLIB_SOURCES}
    ${CMAKE_BINARY_DIR}/binary_info.F90
    )

add_dependencies(lsutillib generate_binary_info)

target_link_libraries(lsutillib lsutiltypelib_common)

add_library(
    xcfun_interface
    src/xcfun_host/xcfun_host.F90
    )

add_dependencies(xcfun_interface lsutillib_precision)

if(ENABLE_XCFUN)
    set(ExternalProjectCMakeArgs
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
        -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
        -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
        -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
        )
    add_external(xcfun)
    unset(ExternalProjectCMakeArgs)
    include_directories(${PROJECT_BINARY_DIR}/external/xcfun-build)
    add_dependencies(xcfun_interface xcfun)
    add_definitions(-DVAR_XCFUN)
    set(LSDALTON_EXTERNAL_LIBS
        ${PROJECT_BINARY_DIR}/external/lib/libxcfun_f90_bindings.a
        ${PROJECT_BINARY_DIR}/external/lib/libxcfun.a
        ${LSDALTON_EXTERNAL_LIBS}
        )
endif()


add_library(
    fmmlib
    ${FMM_SOURCES}
    ${FMM_C_SOURCES}
    )


add_dependencies(fmmlib lsutillib_precision)
add_dependencies(fmmlib lsutillib_common1)
add_dependencies(fmmlib lsutillib_common2)
add_dependencies(fmmlib lsutillib_common3)
add_dependencies(fmmlib lsutillib_common4)
add_dependencies(fmmlib lsutillib_common5)
add_dependencies(fmmlib lsutillib_common6)
add_dependencies(fmmlib lsutillib_common7)
add_dependencies(fmmlib lsutillib_common8)
add_dependencies(fmmlib lsutiltypelib_common)

add_library(
    dftfunclib
    ${DFTFUNC_SOURCES}
    ${DFTFUNC_F_SOURCES}
    )

target_link_libraries(dftfunclib fmmlib)

add_library(
    lsintlib
    ${LSINT_SOURCES}
    )

target_link_libraries(lsintlib dftfunclib)
add_dependencies(lsintlib xcfun_interface)
add_dependencies(lsintlib pdpacklib)
add_dependencies(lsintlib lsutillib)
add_dependencies(lsintlib xcfun_interface)

# https://gitlab.com/dalton/IchorIntegralLibrary
include(IchorIntegralLibrary)

# https://gitlab.com/pett/tensor_lib
include(TensorLibrary)

add_library(
    pbclib
    ${PBC_FORTRAN_SOURCES}
    )

target_link_libraries(pbclib lsintlib)

add_library(
    wannierlib
	 ${WANNIER_FORTRAN_SOURCES}
    )

target_link_libraries(wannierlib lsintlib)
target_link_libraries(wannierlib linearslib)


add_library(
    ddynamlib
    ${DDYNAM_SOURCES}
    )

target_link_libraries(ddynamlib lsintlib)

add_library(
    solverutillib
    ${SOLVERUTIL_SOURCES}
    )

target_link_libraries(solverutillib lsintlib)

add_library(
    rspsolverlib
    ${RSPSOLVER_SOURCES}
    )

target_link_libraries(rspsolverlib solverutillib)

if(ENABLE_RSP)
    set(ExternalProjectCMakeArgs
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
        -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
        -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
        -DPARENT_MODULE_DIR=${PROJECT_BINARY_DIR}/modules
        )
    add_external(ls-openrsp)
    unset(ExternalProjectCMakeArgs)
    set(LSDALTON_EXTERNAL_LIBS
        ${PROJECT_BINARY_DIR}/external/lib/libopenrsp.a
        ${LSDALTON_EXTERNAL_LIBS}
        )

    add_dependencies(ls-openrsp ls-matrix-defop)
    add_dependencies(ls-openrsp solverutillib)
    add_dependencies(ls-openrsp rspsolverlib)
    add_dependencies(ls-openrsp lsutiltypelib_common)
endif()

add_library(
    linearslib
    ${LINEARS_SOURCES}
    )

target_link_libraries(linearslib rspsolverlib)
if(ENABLE_RSP)
add_dependencies(linearslib ls-openrsp)
add_dependencies(linearslib ls-matrix-defop)
endif()

if(ENABLE_REAL_SP)
   set(CCSDPT_SINGLE_PREC_SOURCE
       ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_kernels_sp.F90
       ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_full_sp.F90
       ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_dec_sp.F90
       )
endif()

if(ENABLE_REAL_SP)
   get_directory_property(LIST_OF_DEFINITIONS DIRECTORY ${CMAKE_SOURCE_DIR} COMPILE_DEFINITIONS)
   if(${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_kernels.F90 IS_NEWER_THAN ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_kernels_sp.F90 OR
     ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_full.F90 IS_NEWER_THAN ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_full_sp.F90 OR
     ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_dec.F90 IS_NEWER_THAN ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_dec_sp.F90)
     add_custom_command(
     OUTPUT
     ${CCSDPT_SINGLE_PREC_SOURCE}
     COMMAND
     bash ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_sp.sh CMAKE_BUILD=${CMAKE_SOURCE_DIR}/src/deccc ${LIST_OF_DEFINITIONS}
     DEPENDS
     ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_kernels.F90
     ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_full.F90
     ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_dec.F90
     ${CMAKE_SOURCE_DIR}/src/deccc/ccsdpt_sp.sh
     )
   endif()
   unset(LIST_OF_DEFINITIONS)
endif()

if(ENABLE_DEC)
  if(ENABLE_REAL_SP)
    add_library(
      declib
      ${CCSDPT_SINGLE_PREC_SOURCE}
      ${DEC_SOURCES}
      )
  else()
    add_library(
      declib
      ${DEC_SOURCES}
      )
  endif()

  target_link_libraries(declib lsutiltypelib_common)
  target_link_libraries(declib lsutillib_common1)
  target_link_libraries(declib lsutillib_common2)
  target_link_libraries(declib lsutillib_common3)
  target_link_libraries(declib lsutillib_common4)
  target_link_libraries(declib lsutillib_common5)
  target_link_libraries(declib lsutillib_common6)
  target_link_libraries(declib lsutillib_common7)
  target_link_libraries(declib lsutillib_common8)
  target_link_libraries(declib lsintlib)
  target_link_libraries(declib linearslib)
endif()

add_library(
    rsp_propertieslib
    ${RSP_PROPERTIES_SOURCES}
    )
add_dependencies(rsp_propertieslib linearslib)
target_link_libraries(rsp_propertieslib lsintlib)

add_library(
    geooptlib
    ${GEOOPT_SOURCES}
    )

target_link_libraries(geooptlib lsintlib)

# QcMatrix
if(ENABLE_QCMATRIX)
    add_subdirectory(src/qcmatrix ${CMAKE_BINARY_DIR}/qcmatrix)
    add_definitions(-DENABLE_LS_QCMATRIX)
    add_dependencies(linearslib ls_qcmatrix_wrapper)
    set(LSDALTON_EXTERNAL_LIBS
        ${LS_QCMATRIX_LIBS}
        ${LSDALTON_EXTERNAL_LIBS})
endif()

# OpenRSP
if(ENABLE_OPENRSP)
    add_subdirectory(src/openrsp ${CMAKE_BINARY_DIR}/openrsp)
    add_definitions(-DENABLE_LS_OPENRSP)
    add_dependencies(linearslib ls_openrsp_wrapper)
    set(LSDALTON_EXTERNAL_LIBS
        ${OPENRSP_LIBS}
        ${LSDALTON_EXTERNAL_LIBS})
    include_directories(${OPENRSP_HEADER_DIR})
    link_directories(${OPENRSP_LIB_DIR})
endif()

add_library(
    lsdaltonmain
    ${LSDALTONMAIN_FORTRAN_SOURCES}
    )

target_link_libraries(lsdaltonmain pbclib)
target_link_libraries(lsdaltonmain wannierlib)
target_link_libraries(lsdaltonmain geooptlib)
target_link_libraries(lsdaltonmain linearslib)
if(ENABLE_DEC)
  target_link_libraries(lsdaltonmain declib)
endif()
target_link_libraries(lsdaltonmain ddynamlib)
target_link_libraries(lsdaltonmain rsp_propertieslib)
target_link_libraries(lsdaltonmain rspsolverlib)
target_link_libraries(lsdaltonmain xcfun_interface)
if(ENABLE_QCMATRIX)
    target_link_libraries(lsdaltonmain
                          ls_qcmatrix_wrapper
                          ${LS_QCMATRIX_LIBS})
endif()
if(ENABLE_OPENRSP)
    target_link_libraries(lsdaltonmain
                          ls_openrsp_wrapper
                          ${OPENRSP_LIBS})
endif()

if(ENABLE_PCMSOLVER)
    target_link_libraries(lsdaltonmain lspcm)
    add_dependencies(lspcm pcmsolver)
    add_dependencies(lsdaltonmain  pcmsolver lspcm)
    add_dependencies(linearslib    pcmsolver lspcm)
    add_dependencies(solverutillib pcmsolver lspcm)
    add_dependencies(lspcm lsutillib lsintlib)
endif()

if(ENABLE_CUDA)
    find_package(CUDA)
endif()
if(CUDA_FOUND)
    # this below is a bit convoluted but here we make
    # sure that the CUDA sources are compiled with GNU always
    # this makes life easier if LSDalton is compiled with Intel
    add_definitions(-DENABLE_CUDA)
    set(ExternalProjectCMakeArgs
        -DCMAKE_C_COMPILER=gcc
        -DCMAKE_CXX_COMPILER=g++
        )
    ExternalProject_Add(cuda_interface
        SOURCE_DIR  ${PROJECT_SOURCE_DIR}/src/cuda
        BINARY_DIR  ${PROJECT_BINARY_DIR}/cuda/build
        STAMP_DIR   ${PROJECT_BINARY_DIR}/cuda/stamp
        TMP_DIR     ${PROJECT_BINARY_DIR}/cuda/tmp
        DOWNLOAD_COMMAND ""
        INSTALL_COMMAND ""
        )
    include_directories(${PROJECT_SOURCE_DIR}/src/cuda)
    set(LSDALTON_EXTERNAL_LIBS
        ${PROJECT_BINARY_DIR}/cuda/build/libcuda_interface.a
        ${CUDA_LIBRARIES}
        ${LSDALTON_EXTERNAL_LIBS}
        )
    add_dependencies(lsdaltonmain cuda_interface)
endif()

if(NOT ENABLE_CHEMSHELL)
    add_executable(
        lsdalton.x
        ${CMAKE_SOURCE_DIR}/src/lsdaltonsrc/lsdalton_wrapper.f90
        ${LINK_FLAGS}
        )

    if(ENABLE_LSLIB)
        add_executable(
            lslib_tester.x
            ${LSLIB_SOURCES}
            ${LINK_FLAGS}
            )

        # we always want to compile lslib_tester.x along with lsdalton.x
        add_dependencies(lsdalton.x lslib_tester.x)
    endif()

    if(MPI_FOUND)
        # Simen's magic fix for Mac/GNU/OpenMPI
        if(${CMAKE_SYSTEM_NAME} STREQUAL "Darwin")
            if(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
                SET_TARGET_PROPERTIES(lsdalton.x     PROPERTIES LINK_FLAGS "-Wl,-commons,use_dylibs")
                if(ENABLE_LSLIB)
                    SET_TARGET_PROPERTIES(lslib_tester.x PROPERTIES LINK_FLAGS "-Wl,-commons,use_dylibs")
                endif()
            endif()
        endif()
    endif()
endif()



MERGE_STATIC_LIBS(
    lsint
    lsintlib
    )

set(LSDALTON_LIBS)
set(LSDALTON_LIBS ${LSDALTON_LIBS} rsp_propertieslib)
if(ENABLE_OPENRSP)
    set(LSDALTON_LIBS ${LSDALTON_LIBS} ls_openrsp_wrapper)
endif()
if(ENABLE_QCMATRIX)
    set(LSDALTON_LIBS ${LSDALTON_LIBS} ls_qcmatrix_wrapper)
endif()
if(ENABLE_PCMSOLVER)
	set(LSDALTON_LIBS ${LSDALTON_LIBS} lspcm)
endif()
set(LSDALTON_LIBS ${LSDALTON_LIBS}
    lsdaltonmain
    xcfun_interface
    geooptlib
    linearslib
    rspsolverlib
    solverutillib
    )
if(ENABLE_DEC)
  set(LSDALTON_LIBS ${LSDALTON_LIBS} declib)
endif()
set(LSDALTON_LIBS ${LSDALTON_LIBS}
    pbclib
    ddynamlib
    lsint
    dftfunclib
    fmmlib
    lsutillib
    lsutiltypelib_common
    pdpacklib
    matrixulib
    matrixolib
    lsutillib_common8
    lsutillib_common7
    lsutillib_common6
    lsutillib_common5
    lsutillib_common4
    lsutillib_common3
    lsutillib_common2
    lsutillib_common1
    matrixmlib
    cuda_gpu_interfaces
    lsutillib_precision
)


#DO NOT ALWAYS USE stdc++ SINCE THIS IS ONLY!!!! THE GNU STDC++ LIB
if(CMAKE_Fortran_COMPILER_ID MATCHES Cray)
   set(USE_GNU_STDCXX_LIB "")
else()
   set(USE_GNU_STDCXX_LIB "stdc++")
endif()

if(NOT ENABLE_CHEMSHELL) #Do not build executable when building chemshell
    #Generates the main LSDALTON executable lsdalton.x
    target_link_libraries(
        lsdalton.x
        ${LSDALTON_LIBS}
        ${EXTERNAL_LIBS}
        ${LSDALTON_EXTERNAL_LIBS}
        ${USE_GNU_STDCXX_LIB}
        ${PCMSOLVER_LIBS}
        )

    #Build the LSLIB tester lslib_tester.x
    if(ENABLE_LSLIB)
        MERGE_STATIC_LIBS(
            lsdalton
            ${LSDALTON_LIBS}
            )
        target_link_libraries(
            lsdalton
            ${EXTERNAL_LIBS}
            ${LSDALTON_EXTERNAL_LIBS}
            ${USE_GNU_STDCXX_LIB}
            )
        target_link_libraries(
            lslib_tester.x
            lsdalton
            ${PCMSOLVER_LIBS}
            )
        add_dependencies(lsdalton CheckLSDALTON)
    endif()
endif()

# check the LSDALTON source with a python script
add_custom_command(
   OUTPUT ${PROJECT_BINARY_DIR}/check-source # this is just a dummy
   COMMAND ${CMAKE_COMMAND} -P ${PROJECT_SOURCE_DIR}/cmake/CheckLSDALTON.cmake
   WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
)

add_custom_target(
   CheckLSDALTON
   ALL DEPENDS ${PROJECT_BINARY_DIR}/check-source
)

add_dependencies(lsdalton.x CheckLSDALTON)
