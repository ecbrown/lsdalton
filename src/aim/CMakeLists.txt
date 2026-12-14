set(_aim_sources
  ${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_wfx.F90
  )

if(ENABLE_AIM_H5 AND HDF5_FOUND)
  list(APPEND _aim_sources
    ${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_h5.c
    )
  set_source_files_properties(${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_h5.c
    PROPERTIES
      C_STANDARD 17
      C_STANDARD_REQUIRED ON
      C_EXTENSIONS OFF
    )
endif()

add_library(lsdalton_aim
  STATIC
    ${_aim_sources}
  )

target_link_libraries(lsdalton_aim
  PUBLIC
    lsutil
    LSint
    linears
  )

if(ENABLE_AIM_H5 AND HDF5_FOUND)
  target_include_directories(lsdalton_aim PRIVATE ${HDF5_C_INCLUDE_DIRS} ${HDF5_INCLUDE_DIRS})
  target_link_libraries(lsdalton_aim PUBLIC ${HDF5_C_LIBRARIES} Threads::Threads)
endif()
