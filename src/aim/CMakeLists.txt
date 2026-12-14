add_library(lsdalton_aim
  STATIC
    ${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_wfx.F90
  )

target_link_libraries(lsdalton_aim
  PUBLIC
    lsutil
    LSint
    linears
  )
