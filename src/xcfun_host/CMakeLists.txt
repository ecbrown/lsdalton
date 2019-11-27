include(ExternalProject)
ExternalProject_Add(xcfun
  DOWNLOAD_COMMAND
    echo
  DOWNLOAD_DIR
    ${PROJECT_SOURCE_DIR}
  SOURCE_DIR
    ${PROJECT_SOURCE_DIR}/external/xcfun
  BINARY_DIR
    ${PROJECT_BINARY_DIR}/external/xcfun-build
  STAMP_DIR
    ${PROJECT_BINARY_DIR}/external/xcfun-stamp
  TMP_DIR
    ${PROJECT_BINARY_DIR}/external/xcfun-tmp
  INSTALL_DIR
    ${PROJECT_BINARY_DIR}/external
  CMAKE_ARGS
    -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
    -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
    -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
    -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
    -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
    -DEXTRA_Fortran_FLAGS=${EXTRA_Fortran_FLAGS}
    -DEXTRA_C_FLAGS=${EXTRA_C_FLAGS}
    -DEXTRA_CXX_FLAGS=${EXTRA_CXX_FLAGS}
    -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON
  )

add_library(xcfun_host
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/xcfun_host.F90
  )
add_dependencies(xcfun_host xcfun)

target_compile_options(xcfun_host
  PRIVATE
    "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_include_directories(xcfun_host
  PUBLIC
    ${PROJECT_BINARY_DIR}/external/xcfun-build
  )

target_link_libraries(xcfun_host
  PUBLIC
    lsutil
    ${PROJECT_BINARY_DIR}/external/lib/libxcfun_f90_bindings.a
    ${PROJECT_BINARY_DIR}/external/lib/libxcfun.a
  )

target_link_libraries(lsdalton
  PUBLIC
    xcfun_host
  )
add_dependencies(lsdalton xcfun)
