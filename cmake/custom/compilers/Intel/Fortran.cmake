list(APPEND LSDALTON_Fortran_FLAGS
  "-fpp"
  "-assume byterecl"
  )

if(DEFINED MKL_FLAG)
  list(APPEND LSDALTON_Fortran_FLAGS
    ${MKL_FLAG}
    )
endif()

if(ENABLE_STATIC_LINKING)
  list(APPEND LSDALTON_Fortran_FLAGS
    "-static"
    "-static-libgcc"
    "-static-intel"
    )
endif()

list(APPEND LSDALTON_Fortran_FLAGS_DEBUG
  "-Wall"
  "-O0"
  "-g"
  "-traceback"
  )

list(APPEND LSDALTON_Fortran_FLAGS_RELEASE
  "-O3"
  "-ip"
  )

set_property(
  GLOBAL
  PROPERTY
    COMPILE_DEFINITIONS VAR_IFORT
  )
