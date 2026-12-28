# Copyright (C) 2026 Eric C. Brown
set(_aim_sources
  ${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_wfx.F90
  )

# The hosted C sources are ISO C17. The bundle itself is built with -Werror=vla -Werror (no -Wall: it is a generated
# single file); the host-owned C files also get -Wall -Wextra.
set(_aim_c_host_options "")
set(_aim_c_bundle_options "")
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang|IntelLLVM")
  set(_aim_c_host_options "-Wall;-Wextra;-Werror=vla;-Werror")
  set(_aim_c_bundle_options "-Werror=vla;-Werror;-ffp-contract=off")
endif()

if(ENABLE_AIM_H5 AND HDF5_FOUND)
  list(APPEND _aim_sources
    ${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_h5.c
    )
  set_source_files_properties(${CMAKE_CURRENT_LIST_DIR}/lsdalton_aim_h5.c
    PROPERTIES
      COMPILE_OPTIONS "${_aim_c_host_options}"
    )
endif()

if(AIM_DIRECT)
  list(APPEND _aim_sources
    ${CMAKE_CURRENT_LIST_DIR}/aim.c
    ${CMAKE_CURRENT_LIST_DIR}/aim_host_basins.c
    ${CMAKE_CURRENT_LIST_DIR}/aim_lsdalton_bridge.F90
    )

  # Definitions of the hosted bundle. System BLAS/LAPACK is used when LSDalton found one; the expected integer
  # width of that library is declared so that a mismatch makes the bundle fall back to its built-in math.
  set(_aim_c_defs "")
  if(ENABLE_AIM_H5 AND HDF5_FOUND)
    list(APPEND _aim_c_defs "AIM_HAVE_HDF5=1")
  endif()
  set(_aim_use_system_math OFF)
  if(BLAS_LIBRARIES AND LAPACK_LIBRARIES)
    set(_aim_use_system_math ON)
    list(APPEND _aim_c_defs "AIM_HAVE_SYSTEM_BLAS_LAPACK=1")
    if(ENABLE_64BIT_INTEGERS)
      list(APPEND _aim_c_defs "AIM_BLAS_ILP64=1")
    else()
      list(APPEND _aim_c_defs "AIM_BLAS_LP64=1")
    endif()
  endif()

  set_source_files_properties(${CMAKE_CURRENT_LIST_DIR}/aim.c
    PROPERTIES
      COMPILE_OPTIONS "${_aim_c_bundle_options}"
      COMPILE_DEFINITIONS "${_aim_c_defs}"
    )
  set_source_files_properties(${CMAKE_CURRENT_LIST_DIR}/aim_host_basins.c
    PROPERTIES
      COMPILE_OPTIONS "${_aim_c_host_options};-ffp-contract=off"
      COMPILE_DEFINITIONS "${_aim_c_defs}"
    )
endif()

add_library(lsdalton_aim
  STATIC
    ${_aim_sources}
  )

# CMake knows C17 from 3.21 on; for older versions the flag is given directly.
if(CMAKE_VERSION VERSION_LESS 3.21)
  target_compile_options(lsdalton_aim PRIVATE $<$<COMPILE_LANGUAGE:C>:-std=c17>)
else()
  set_target_properties(lsdalton_aim
    PROPERTIES
      C_STANDARD 17
      C_STANDARD_REQUIRED ON
      C_EXTENSIONS OFF
    )
endif()

# The Fortran flags of LSDalton, among them the one for 64-bit integers, as in LSint.
target_compile_options(lsdalton_aim
  PRIVATE
    "$<$<COMPILE_LANGUAGE:Fortran>:${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}>"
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

if(AIM_DIRECT)
  target_include_directories(lsdalton_aim PRIVATE ${CMAKE_CURRENT_LIST_DIR})
  if(_aim_use_system_math)
    target_link_libraries(lsdalton_aim PUBLIC ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
  endif()
  target_link_libraries(lsdalton_aim PUBLIC m Threads::Threads)
endif()
