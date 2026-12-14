add_library(lsdaltonsrc
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/ADMMbasisOpt.F90
    ${CMAKE_CURRENT_LIST_DIR}/Energy_and_deriv.F90
    ${CMAKE_CURRENT_LIST_DIR}/InteractionEnergy.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSDALTON.F90
    ${CMAKE_CURRENT_LIST_DIR}/LS_optimizer.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSdynamics.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSlib.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSlibState.F90
    ${CMAKE_CURRENT_LIST_DIR}/Profile.F90
    ${CMAKE_CURRENT_LIST_DIR}/configuration.F90
    ${CMAKE_CURRENT_LIST_DIR}/init_lsdalton.F90
    ${CMAKE_CURRENT_LIST_DIR}/lsmpiSlave.F90
    ${CMAKE_CURRENT_LIST_DIR}/numerical_derivatives.F90
  )

target_compile_options(lsdaltonsrc
  PRIVATE
    "${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_include_directories(lsdaltonsrc
  PRIVATE
    "$<$<BOOL:${ENABLE_TENSORS}>:${PROJECT_BINARY_DIR}/_deps/scatelib_sources-build/modules>"
  )

target_link_libraries(lsdaltonsrc
  PUBLIC
    rsp_properties
    pbc2
    wannier
    "$<$<BOOL:${ENABLE_DEC}>:deccc>"
    "$<$<BOOL:${ENABLE_AIM_WFX}>:lsdalton_aim>"
  )

target_link_libraries(lsdalton
  PUBLIC
    lsdaltonsrc
  )
