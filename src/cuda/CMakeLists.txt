# FIXME What's this doing here? Is this actually used?
add_library(cuda
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/gpu_interfaces.F90
    ${CMAKE_CURRENT_LIST_DIR}/BlockedDgemm.F90
  )

target_link_libraries(cuda
  PUBLIC
    lsutil
  )

target_link_libraries(lsdalton
  PUBLIC
    cuda
  )
