# FIXME What's this doing here? Is this actually used?
add_library(cuda
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/gpu_interfaces.F90
    ${CMAKE_CURRENT_LIST_DIR}/BlockedDgemm.F90
  )

target_compile_options(cuda
  PRIVATE
    "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(cuda
  PUBLIC
    lsutil
  )

target_link_libraries(lsdalton
  PUBLIC
    cuda
  )
