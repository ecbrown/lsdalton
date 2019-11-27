add_library(geomopt
  OBJECT
   ${CMAKE_CURRENT_LIST_DIR}/LSopt-input.F90
   ${CMAKE_CURRENT_LIST_DIR}/ls_opt.F90
   ${CMAKE_CURRENT_LIST_DIR}/ls_opt2.F90
   ${CMAKE_CURRENT_LIST_DIR}/ls_redint.F90
   ${CMAKE_CURRENT_LIST_DIR}/q_to_x.F90
   ${CMAKE_CURRENT_LIST_DIR}/dqdx.cpp
  )

string (REPLACE ";" " " _flags "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}")
set_source_files_properties(
  ${CMAKE_CURRENT_LIST_DIR}/LSopt-input.F90
  ${CMAKE_CURRENT_LIST_DIR}/ls_opt.F90
  ${CMAKE_CURRENT_LIST_DIR}/ls_opt2.F90
  ${CMAKE_CURRENT_LIST_DIR}/ls_redint.F90
  ${CMAKE_CURRENT_LIST_DIR}/q_to_x.F90
  PROPERTIES
    COMPILE_FLAGS
      "${_flags}"
  )

string (REPLACE ";" " " _flags "${CMAKE_CXX_FLAGS};${LSDALTON_CXX_FLAGS};${CMAKE_CXX_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_CXX_FLAGS_${CMAKE_BUILD_TYPE}}")
set_source_files_properties(
  ${CMAKE_CURRENT_LIST_DIR}/dqdx.cpp
  PROPERTIES
    COMPILE_FLAGS
      "${_flags}"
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
