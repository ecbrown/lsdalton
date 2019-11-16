add_library(geomopt
  OBJECT
   ${CMAKE_CURRENT_LIST_DIR}/LSopt-input.F90
   ${CMAKE_CURRENT_LIST_DIR}/ls_opt.F90
   ${CMAKE_CURRENT_LIST_DIR}/ls_opt2.F90
   ${CMAKE_CURRENT_LIST_DIR}/ls_redint.F90
   ${CMAKE_CURRENT_LIST_DIR}/q_to_x.F90
   ${CMAKE_CURRENT_LIST_DIR}/dqdx.cpp
  )

target_link_libraries(geomopt
  PUBLIC
    lsutil
    LSint
  )

target_link_libraries(lsdalton
  PUBLIC
    geomopt
  )
