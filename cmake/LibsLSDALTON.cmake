set(LSDALTON_EXTERNAL_LIBS)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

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


if(ENABLE_RSP)
    target_sources(lsdalton
    PUBLIC
    ${PROJECT_SOURCE_DIR}/external/ls-matrix-defop/src/matrix_backend.F90
    ${PROJECT_SOURCE_DIR}/external/ls-matrix-defop/src/matrix_defop.F90
    ${PROJECT_SOURCE_DIR}/external/ls-matrix-defop/src/matrix_lowlevel.F90
    ${PROJECT_SOURCE_DIR}/external/ls-openrsp/src/rsp_contribs.F90
    ${PROJECT_SOURCE_DIR}/external/ls-openrsp/src/rsp_equations.F90
    )
endif()

target_sources(lsdalton
  PUBLIC
    ${CMAKE_BINARY_DIR}/binary_info.F90
    ${PROJECT_SOURCE_DIR}/src/xcfun_host/xcfun_host.F90
    )

if(ENABLE_XCFUN)
    set(ExternalProjectCMakeArgs
        -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
        -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
        -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
        -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
        -DEXTRA_Fortran_FLAGS=${EXTRA_Fortran_FLAGS}
        -DEXTRA_C_FLAGS=${EXTRA_C_FLAGS}
        -DEXTRA_CXX_FLAGS=${EXTRA_CXX_FLAGS}
        -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
        )
    add_external(xcfun)
    unset(ExternalProjectCMakeArgs)
    include_directories(${PROJECT_BINARY_DIR}/external/xcfun-build)
    add_dependencies(lsdalton xcfun)
    add_definitions(-DVAR_XCFUN)
    set(LSDALTON_EXTERNAL_LIBS
        ${PROJECT_BINARY_DIR}/external/lib/libxcfun_f90_bindings.a
        ${PROJECT_BINARY_DIR}/external/lib/libxcfun.a
        ${LSDALTON_EXTERNAL_LIBS}
        )
endif()

# https://gitlab.com/pett/tensor_lib
include(TensorLibrary)

# QcMatrix
if(ENABLE_QCMATRIX)
    add_subdirectory(src/qcmatrix ${CMAKE_BINARY_DIR}/qcmatrix)
    add_definitions(-DENABLE_LS_QCMATRIX)
    set(LSDALTON_EXTERNAL_LIBS
        ${LS_QCMATRIX_LIBS}
        ${LSDALTON_EXTERNAL_LIBS})
endif()

# OpenRSP
if(ENABLE_OPENRSP)
    add_subdirectory(src/openrsp ${CMAKE_BINARY_DIR}/openrsp)
    add_definitions(-DENABLE_LS_OPENRSP)
    include_directories(${OPENRSP_HEADER_DIR})
    set(LSDALTON_EXTERNAL_LIBS
        ${OPENRSP_LIBS}
        ${LSDALTON_EXTERNAL_LIBS})
endif()

if(ENABLE_FRAME)
    add_definitions(-DENABLE_FRAME)
endif()
add_subdirectory(src/FraME ${CMAKE_BINARY_DIR}/external/FraME)
set(LSDALTON_EXTERNAL_LIBS
    ${FraME_LIBS}
    ${LSDALTON_EXTERNAL_LIBS})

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
    add_dependencies(lsdalton cuda_interface)
endif()

set_target_properties(lsdalton PROPERTIES LINKER_LANGUAGE Fortran)

if(NOT ENABLE_CHEMSHELL)
    add_executable(
        lsdalton.x
        ${CMAKE_SOURCE_DIR}/src/lsdaltonsrc/lsdalton_wrapper.f90
        ${LINK_FLAGS}
        )
    set_target_properties(lsdalton.x PROPERTIES LINKER_LANGUAGE Fortran)

    if(ENABLE_LSLIB)
        add_dependencies(lsdalton.x lslib_tester.x)
    endif()


    if(MPI_FOUND)
        # Simen's magic fix for Mac/GNU/OpenMPI
        if(${CMAKE_SYSTEM_NAME} STREQUAL "Darwin")
            if(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
                SET_TARGET_PROPERTIES(lsdalton.x     PROPERTIES LINK_FLAGS "-Wl,-commons,use_dylibs")
            endif()
        endif()
    endif()
endif()


if(ENABLE_LSLIB)
    add_executable(
        lslib_tester.x
        ${PROJECT_SOURCE_DIR}/src/lsdaltonsrc/LSlib_tester.F90
        ${LINK_FLAGS}
        )
    set_target_properties(lslib_tester.x PROPERTIES LINKER_LANGUAGE Fortran)
    target_link_libraries(lslib_tester.x lsdalton)
    if(MPI_FOUND)
        # Simen's magic fix for Mac/GNU/OpenMPI
        if(${CMAKE_SYSTEM_NAME} STREQUAL "Darwin")
            if(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
                SET_TARGET_PROPERTIES(lslib_tester.x PROPERTIES LINK_FLAGS "-Wl,-commons,use_dylibs")
            endif()
        endif()
    endif()
endif()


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
        lsdalton
        ${EXTERNAL_LIBS}
        ${LSDALTON_EXTERNAL_LIBS}
        ${USE_GNU_STDCXX_LIB}
        ${PCMSOLVER_LIBS}
        ${EXTERNAL_LIBS}
        )
     add_dependencies(lsdalton.x CheckLSDALTON)
endif()

if(ENABLE_PYTHON_INTERFACE)
    add_dependencies(lsdaltonpy lsdalton)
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

