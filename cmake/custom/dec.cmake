#.rst:
#
# autocmake.yml configuration::
#
#   docopt:
#     - "--dec Compile for Chemshell [default: False]."
#   define: "'-DENABLE_DEC={0}'.format(arguments['--dec'])"

option(ENABLE_DEC "Enable Divide-Expand-Consolidate module" OFF)
option(FORCE_DEC "Force Enable Divide-Expand-Consolidate module" OFF)

option(ENABLE_TENSORS "Enable parallel distributed tensors" OFF)
option(TENSORS_ENABLE_REQUEST_MPI3 "Enable request based one-sided MPI3 routines" OFF)
option(TENSORS_ENABLE_BRUTE_FORCE_FLUSH "Brute force flushing of MPI windows" OFF)

if(ENABLE_DEC)
  if(ENABLE_MPI)
    if(NOT HAS_MPI3_FEATURES)
      set(ENABLE_DEC OFF CACHE BOOL "Enable Divide-Expand-Consolidate module" FORCE)
      message(STATUS "DEC deactivated due to missing MPI3 features")
    endif()
  endif()
  if(NOT HAS_PTR_RESHAPE)
    set(ENABLE_DEC OFF CACHE BOOL "Enable Divide-Expand-Consolidate module" FORCE)
    message(STATUS "DEC deactivated due to missing POINTER RESHAPE features")
  endif()
endif()

if(FORCE_DEC)
  set(ENABLE_DEC ON CACHE BOOL "Enable Divide-Expand-Consolidate module" FORCE)
  message(STATUS "DEC enforced due to FORCE_DEC")
endif()

if(TENSORS_ENABLE_REQUEST_MPI3 AND TENSORS_ENABLE_BRUTE_FORCE_FLUSH)
  message(FATAL_ERROR "Only one of the options TENSORS_ENABLE_REQUEST_MPI3, TENSORS_ENABLE_BRUTE_FORCE_FLUSH allowed ")
endif()
