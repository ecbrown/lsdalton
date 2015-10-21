# Wrapper of OpenRSP library
add_library(ls_openrsp_wrapper
            ls_openrsp_perturbations.F90
            ls_openrsp_callback.F90
            ls_openrsp_wrapper.F90)

# Since QcMatrix library generates a header file in its build directory,
# and OpenRSP needs this header file and other header files in the
# source repository of QcMatrix library, and the macro add_external()
# does not use the command LIST_SEPARATOR to separate items, we
# respectively send these two header file directories by defining
# QCMATRIX_INCLUDE_DIR and PARENT_INCLUDE_DIR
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
    -DCMAKE_Fortran_FLAGS=${CMAKE_Fortran_FLAGS}
    -DOPENRSP_PERTURBATION_FREE=OFF
    -DOPENRSP_USER_CONTEXT=ON
    -DLIB_OPENRSP_NAME=ls_openrsp
    -DOPENRSP_CXX_API=OFF
    -DOPENRSP_F03_API=ON
    -DOPENRSP_TEST_EXECUTABLE=OFF
    -DQCMATRIX_LIB=${LS_QCMATRIX_LIBS}
    -DQCMATRIX_INCLUDE_DIR=${PROJECT_SOURCE_DIR}/external/qcmatrix/include
    -DQCMATRIX_MODULE_DIR=${CMAKE_Fortran_MODULE_DIRECTORY}
    -DPARENT_INCLUDE_DIR=${PROJECT_BINARY_DIR}/external/qcmatrix-build
    -DPARENT_MODULE_DIR=${CMAKE_Fortran_MODULE_DIRECTORY}
   )
add_external(openrsp)

set(LS_OPENRSP_LIBS
    ${PROJECT_BINARY_DIR}/external/lib/libls_openrsp.a)
set(LS_OPENRSP_LIBS
    ${LS_OPENRSP_LIBS}
    PARENT_SCOPE)

add_dependencies(openrsp qcmatrix)
add_dependencies(ls_openrsp_wrapper ls_qcmatrix_wrapper)
add_dependencies(ls_openrsp_wrapper qcmatrix)
add_dependencies(ls_openrsp_wrapper openrsp)
add_dependencies(ls_openrsp_wrapper solverutillib)
add_dependencies(ls_openrsp_wrapper rspsolverlib)
