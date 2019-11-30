add_library(deccc
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/array4_memory.F90
    ${CMAKE_CURRENT_LIST_DIR}/CABS.F90
    ${CMAKE_CURRENT_LIST_DIR}/mp2.F90
    ${CMAKE_CURRENT_LIST_DIR}/rimp2.F90
    ${CMAKE_CURRENT_LIST_DIR}/ri_util.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsdpt_driver.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsdpt_kernels.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsdpt_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsdpt_full.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsdpt_dec.F90
    ${CMAKE_CURRENT_LIST_DIR}/crop_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/cc_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/cc_response_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsd.F90
    ${CMAKE_CURRENT_LIST_DIR}/pno_ccsd.F90
    ${CMAKE_CURRENT_LIST_DIR}/rpa.F90
    ${CMAKE_CURRENT_LIST_DIR}/f12ri_util.F90
    ${CMAKE_CURRENT_LIST_DIR}/f12ri_energycontraction.F90
    ${CMAKE_CURRENT_LIST_DIR}/f12_integrals.F90
    ${CMAKE_CURRENT_LIST_DIR}/rif12_integrals.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_f12routines.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_ccsdf12_routines.F90
    ${CMAKE_CURRENT_LIST_DIR}/f12_routines.F90
    ${CMAKE_CURRENT_LIST_DIR}/cc_driver.F90
    ${CMAKE_CURRENT_LIST_DIR}/cc_integrals.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccarray2_simple.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccarray4_simple.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccorbital.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_atom.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_driver.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_driver_slave.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_main.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_settings.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_utils.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_print.F90
    ${CMAKE_CURRENT_LIST_DIR}/dec_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_driver_f12contractions.F90
    ${CMAKE_CURRENT_LIST_DIR}/fullmolecule.F90
    ${CMAKE_CURRENT_LIST_DIR}/mp2_gradient.F90
    ${CMAKE_CURRENT_LIST_DIR}/rimp2_gradient.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsd_gradient.F90
    ${CMAKE_CURRENT_LIST_DIR}/ccsd_left_trans.F90
    ${CMAKE_CURRENT_LIST_DIR}/fragment_energy.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_driver.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_rimp2.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_rimp2f12.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_laomp2.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_mp2.F90
    ${CMAKE_CURRENT_LIST_DIR}/full_mp3.F90
    ${CMAKE_CURRENT_LIST_DIR}/snoop_main.F90
    ${CMAKE_CURRENT_LIST_DIR}/snoop_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/decmpi.F90
    ${CMAKE_CURRENT_LIST_DIR}/decmpiSlave.F90
    ${CMAKE_CURRENT_LIST_DIR}/ricc2.F90
    ${CMAKE_CURRENT_LIST_DIR}/ricc2_noddy.F90
    ${CMAKE_CURRENT_LIST_DIR}/lofex_tools.F90
    ${CMAKE_CURRENT_LIST_DIR}/cc_response_solver.F90
  )

if(ENABLE_TENSORS)
  include(ExternalProject)
  set(_ScaTeLib_args
      -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
      -DCMAKE_Fortran_COMPILER_ID=${CMAKE_Fortran_COMPILER_ID}
      -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
      -DCMAKE_C_COMPILER_ID=${CMAKE_C_COMPILER_ID}
      -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
      -DCMAKE_CXX_COMPILER_ID=${CMAKE_CXX_COMPILER_ID}
      -DCMAKE_Fortran_FLAGS=${CMAKE_Fortran_FLAGS}
      -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
      -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
      -DENABLE_MPI=${ENABLE_MPI}
#      -DENABLE_OPENMP=${ENABLE_OMP}
      -DENABLE_GPU=${ENABLE_GPU}
      -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
      -DENABLE_REAL_SP=${ENABLE_REAL_SP}
      -DENABLE_CRAY_WRAPPERS=${ENABLE_CRAY_WRAPPERS}
      -DUSE_MPIF_H=${USE_MPIF_H}
      -DENABLE_TENSOR_CLASS=ON
      -DENABLE_REQUEST_BASED_MPI3=${TENSORS_ENABLE_REQUEST_MPI3}
      -DENABLE_BRUTE_FORCE_FLUSH=${TENSORS_ENABLE_BRUTE_FORCE_FLUSH}
      -DBUILT_AS_SUBMODULE=ON
      -DCMAKE_POSITION_INDEPENDENT_CODE=ON
      )

   ExternalProject_Add(ScaTeLib
      SOURCE_DIR ${PROJECT_SOURCE_DIR}/external/ScaTeLib
      BINARY_DIR ${PROJECT_BINARY_DIR}/external/ScaTeLib-build
      STAMP_DIR ${PROJECT_BINARY_DIR}/external/ScaTeLib-stamp
      TMP_DIR ${PROJECT_BINARY_DIR}/external/ScaTeLib-tmp
      INSTALL_DIR ${PROJECT_BINARY_DIR}/external
      CMAKE_ARGS ${_ScaTeLib_args}
      )


  if(CMAKE_Fortran_COMPILER_ID MATCHES Fujitsu)
    target_include_directories(deccc
      PRIVATE
        ${PROJECT_BINARY_DIR}/external/ScaTeLib-build/src
      )
  else()
     target_include_directories(deccc
       PRIVATE
         ${PROJECT_BINARY_DIR}/external/ScaTeLib-build/modules
       )
  endif()

  unset(_ScaTeLib_args)

  target_link_libraries(deccc
    PUBLIC
      ${PROJECT_BINARY_DIR}/external/lib/libScaTeLib.a
    )
endif()

target_compile_definitions(deccc
  PRIVATE
    $<$<BOOL:${TENSORS_ENABLE_REQUEST_MPI3}>:USE_REQUEST_MPI3_ROUTINES>
    $<$<BOOL:${TENSORS_ENABLE_BRUTE_FORCE_FLUSH}>:VAR_BRUTE_FLUSH>
  )

target_compile_options(deccc
  PRIVATE
    "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(lsdalton
  PUBLIC
    deccc
  )
