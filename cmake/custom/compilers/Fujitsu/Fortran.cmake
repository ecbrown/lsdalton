list(APPEND LSDALTON_Fortran_FLAGS_DEBUG
  "-g"
  "-O0"
  )

list(APPEND LSDALTON_Fortran_FLAGS_RELEASE
  "-O0"
  )

set_property(
  GLOBAL
  PROPERTY
    COMPILE_DEFINITIONS "VAR_FUJI"
  )
