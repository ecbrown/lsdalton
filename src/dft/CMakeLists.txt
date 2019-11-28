list(APPEND _c_srcs
  ${CMAKE_CURRENT_LIST_DIR}/fun-example.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-b97-1.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-becke.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-cam-b3lyp.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-camx.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-cam_compx.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-gga.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-hcth120.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-hcth147.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-hcth407.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-hcth93.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-kt.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-lb94.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-lyp.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-optx.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-p86c.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-pbec.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-pbex.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-pw86x.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-pw91c.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-pz81.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-slater.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-vwn.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-revpbex.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-rpbex.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-mpbex.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-pw91x.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-g96.c
  ${CMAKE_CURRENT_LIST_DIR}/fun-lg93.c
  ${CMAKE_CURRENT_LIST_DIR}/functionals.c
  ${CMAKE_CURRENT_LIST_DIR}/general.c
  )

add_library(dft
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/II_util.F90
    "${_c_srcs}"
  )

string (REPLACE ";" " " _flags "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}")
set_source_files_properties(
  ${CMAKE_CURRENT_LIST_DIR}/II_util.F90
  PROPERTIES
    COMPILE_FLAGS
      "${_flags}"
  )

string (REPLACE ";" " " _flags "${CMAKE_C_FLAGS};${LSDALTON_C_FLAGS};${CMAKE_C_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_C_FLAGS_${CMAKE_BUILD_TYPE}}")
set_source_files_properties(
  "${_c_srcs}"
  PROPERTIES
    COMPILE_FLAGS
      "${_flags}"
  )

target_link_libraries(dft
  PUBLIC
    lsutil
  )

target_link_libraries(lsdalton
  PUBLIC
    dft
  )
