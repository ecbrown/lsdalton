# Set directory-global compile definitions. This hurts my eyes
# NOTE Cannot use the target for MPI (as for OpenMP) as we perform some "magic"
#  for other implementations
set_property(
  DIRECTORY
    ${CMAKE_CURRENT_LIST_DIR}
  PROPERTY
    COMPILE_DEFINITIONS
      $<$<BOOL:${ENABLE_XCFUN}>:VAR_XCFUN>
      $<$<BOOL:${ENABLE_FRAME}>:ENABLE_FRAME>
      $<$<BOOL:${ENABLE_PCMSOLVER}>:HAS_PCMSOLVER>
      $<$<TARGET_EXISTS:OpenMP::OpenMP_Fortran>:VAR_OMP>
      $<$<BOOL:${MPI_FOUND}>:VAR_MPI>
      $<$<BOOL:${USE_32BIT_MPI_INTERFACE}>:VAR_MPI_32BIT_INT>
      $<$<BOOL:${MPI3_FEATURES_WORK}>:VAR_HAVE_MPI3>
      $<$<BOOL:${ENABLE_DEC}>:VAR_DEC>
      $<$<BOOL:${ENABLE_64BIT_INTEGERS}>:VAR_64BITS>
  )

add_custom_command(
  OUTPUT
    ${CMAKE_CURRENT_BINARY_DIR}/generated/print_info.c
  COMMAND
     ${CMAKE_COMMAND} -DTARGET_DIR=${CMAKE_CURRENT_BINARY_DIR}
                      -DCMAKE_SYSTEM=${CMAKE_SYSTEM}
                      -DCMAKE_SYSTEM_PROCESSOR=${CMAKE_SYSTEM_PROCESSOR}
                      -DCMAKE_GENERATOR=${CMAKE_GENERATOR}
                      -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
                      -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
                      -DCMAKE_Fortran_COMPILER_VERSION=${CMAKE_Fortran_COMPILER_VERSION}
                      -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
                      -DCMAKE_C_COMPILER_VERSION=${CMAKE_C_COMPILER_VERSION}
                      -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                      -DCMAKE_CXX_COMPILER_VERSION=${CMAKE_CXX_COMPILER_VERSION}
                      -DVERSION_FILE=${PROJECT_SOURCE_DIR}/VERSION
                      -DINSTALL_BASDIR=${PROJECT_BINARY_DIR}/basis
                      -P ${CMAKE_CURRENT_LIST_DIR}/binary-info.cmake
  DEPENDS
    ${CMAKE_CURRENT_LIST_DIR}/print_info.c.in
  BYPRODUCTS
    ${CMAKE_CURRENT_BINARY_DIR}/generated/print_info.c
  WORKING_DIRECTORY
    ${CMAKE_CURRENT_LIST_DIR}
  )

# rebuild print_info.c every time
add_custom_target(
  binary-info
  ALL
  DEPENDS
    ${CMAKE_CURRENT_BINARY_DIR}/generated/print_info.c
  )
# See here for the reason why: https://gitlab.kitware.com/cmake/cmake/issues/18399
set_property(SOURCE ${CMAKE_CURRENT_BINARY_DIR}/generated/print_info.c PROPERTY GENERATED 1)

# define LSDalton library
add_library(lsdalton
  STATIC
    ${CMAKE_CURRENT_BINARY_DIR}/generated/print_info.c
  )
target_link_libraries(lsdalton
  PUBLIC
    $<$<TARGET_EXISTS:OpenMP::OpenMP_Fortran>:OpenMP::OpenMP_Fortran>
    $<$<TARGET_EXISTS:MPI::MPI_Fortran>:MPI::MPI_Fortran>
    ${EXTERNAL_LIBS}
    ${LSDALTON_EXTERNAL_LIBS}
  )

add_dependencies(lsdalton binary-info)

set_target_properties(lsdalton PROPERTIES LINKER_LANGUAGE Fortran)

foreach(_dir
  LSint
  SolverUtilities
  cuda
  ddynam
  dft
  geomopt
  linears
  lsdaltonsrc
  lsutil
  mm
  pbc2
  pdpack
  responsesolver
  rsp_properties
  wannier
  )
  add_subdirectory(${_dir})
endforeach()

if(ENABLE_DEC)
  add_subdirectory(deccc)
endif()

if(ENABLE_QCMATRIX)
  add_subdirectory(qcmatrix)
endif()

if(ENABLE_FRAME)
  add_subdirectory(FraME)
endif()

if(ENABLE_PCMSOLVER)
  add_subdirectory(pcm)
endif()

if(ENABLE_XCFUN)
  add_subdirectory(xcfun_host)
endif()

if(NOT ENABLE_CHEMSHELL)
  add_executable(lsdalton.x
      ${CMAKE_CURRENT_LIST_DIR}/lsdaltonsrc/lsdalton_wrapper.f90
    )
  set_target_properties(lsdalton.x PROPERTIES LINKER_LANGUAGE Fortran)
  target_link_libraries(lsdalton.x
    PRIVATE
      lsdalton
    )
endif()

add_executable(lslib_tester.x
    ${CMAKE_CURRENT_LIST_DIR}/lsdaltonsrc/LSlib_tester.F90
    ${CMAKE_CURRENT_LIST_DIR}/lsdaltonsrc/LSlib_tester_module.F90
  )
set_target_properties(lslib_tester.x PROPERTIES LINKER_LANGUAGE Fortran)
target_link_libraries(lslib_tester.x
  PRIVATE
    lsdalton
  )

