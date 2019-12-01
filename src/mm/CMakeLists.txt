list(APPEND _f_srcs
  ${CMAKE_CURRENT_LIST_DIR}/mm_T_contractors.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_T_pair_builder.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_T_pair_tests.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_T_worker.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_Vff_driver.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_Vff_processor.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_W_contractors.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_W_pair_builder.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_W_worker.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_box_builder.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_box_processor.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_buffers.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_densfit.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_driver.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_global_paras.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_grid_searcher.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_input.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_interface.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_map_builder.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_memory.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_memory_manager.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_overlap_tree.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_sort.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_stats.F90
  ${CMAKE_CURRENT_LIST_DIR}/mm_tree_T_buffer.F90
  ${CMAKE_CURRENT_LIST_DIR}/cbifmm.F90
  )

add_library(mm
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/mm_proc_selector.c
    "${_f_srcs}"
  )

set_property(
  SOURCE
    ${_f_srcs}
  PROPERTY
  COMPILE_FLAGS
    "${CMAKE_Fortran_FLAGS} ${_LSDALTON_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}} ${_LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

set_property(
  SOURCE
    ${CMAKE_CURRENT_LIST_DIR}/mm_proc_selector.c
  PROPERTY
  COMPILE_FLAGS
    "${CMAKE_C_FLAGS} ${_LSDALTON_C_FLAGS} ${CMAKE_C_FLAGS_${CMAKE_BUILD_TYPE}} ${_LSDALTON_C_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(mm
  PUBLIC
    lsutil
  )

target_link_libraries(lsdalton
  PUBLIC
    mm
  )
