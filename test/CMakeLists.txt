add_subdirectory(LSint)
add_subdirectory(LSresponse)
add_subdirectory(ddynam)
add_subdirectory(dft)
add_subdirectory(geomopt)
add_subdirectory(linsca)
add_subdirectory(pbc2)
add_subdirectory(plt)
add_subdirectory(wannier)

if(ENABLE_OPENRSP)
  add_subdirectory(openrsp)
endif()

if(ENABLE_MPI AND ENABLE_SCALAPACK AND NOT USE_32BIT_MPI_INTERFACE)
  add_subdirectory(SCALAPACK)
endif()

if(ENABLE_CSR)
  add_subdirectory(csr)
endif()

if(ENABLE_LSLIB)
  add_subdirectory(LSlib)
endif()

if(ENABLE_DEC)
  add_subdirectory(dectests)
endif()

if(ENABLE_PCMSOLVER)
  add_subdirectory(pcm)
endif()

if(ENABLE_FRAME)
  add_subdirectory(FraME)
endif()

if(ENABLE_CHEMSHELL)
  add_subdirectory(interface)
endif()
