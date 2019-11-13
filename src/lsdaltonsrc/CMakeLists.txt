add_library(lsdaltonsrc
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/numerical_derivatives.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSDALTON.F90
    ${CMAKE_CURRENT_LIST_DIR}/LS_optimizer.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSdynamics.F90
    ${CMAKE_CURRENT_LIST_DIR}/Energy_and_deriv.F90
    ${CMAKE_CURRENT_LIST_DIR}/lsmpiSlave.F90
    ${CMAKE_CURRENT_LIST_DIR}/init_lsdalton.F90
    ${CMAKE_CURRENT_LIST_DIR}/configuration.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSlib.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSlibState.F90
    ${CMAKE_CURRENT_LIST_DIR}/Profile.F90
    ${CMAKE_CURRENT_LIST_DIR}/InteractionEnergy.F90
    ${CMAKE_CURRENT_LIST_DIR}/ADMMbasisOpt.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSlib.F90
    ${CMAKE_CURRENT_LIST_DIR}/LSlibState.F90
    # ${CMAKE_CURRENT_LIST_DIR}/LSlib_tester_module.F90
    #    src/lsdaltonsrc/LSlib_tester.F90
  )

target_link_libraries(lsdaltonsrc
  PRIVATE
    rsp_properties
    pbc2
    wannier
  )

target_link_libraries(lsdalton
  PUBLIC
    lsdaltonsrc
  )
