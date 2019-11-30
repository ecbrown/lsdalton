add_library(cuda
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/BlockedDgemm.F90
    ${CMAKE_CURRENT_LIST_DIR}/gpu_interfaces.F90
  )

set_property(
  SOURCE
    ${CMAKE_CURRENT_LIST_DIR}/BlockedDgemm.F90
    ${CMAKE_CURRENT_LIST_DIR}/gpu_interfaces.F90
  PROPERTY
  COMPILE_FLAGS
    "${CMAKE_Fortran_FLAGS} ${_LSDALTON_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}} ${_LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

if(ENABLE_CUDA)
  enable_language(CUDA)
  target_sources(cuda
    PRIVATE
      ${CMAKE_CURRENT_LIST_DIR}/cuda_api.cu
    )
endif()

target_link_libraries(cuda
  PUBLIC
    lsutil
  )

target_link_libraries(lsdalton
  PUBLIC
    cuda
  )
