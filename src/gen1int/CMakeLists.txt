add_library(gen1int_interface
  OBJECT
    gen1int_shell.F90
    gen1int_api.F90
    gen1int_host.F90
  )

include(FetchContent)
message(STATUS "Fetching and building Gen1Int")
set(_gen1int_sha256
  "70d10a37390f4e42a90b2951cb3fec3e9a870d13"
  )
FetchContent_Declare(gen1int_sources
  QUIET
  URL
    https://gitlab.com/bingao/gen1int/-/archive/${_gen1int_sha256}/gen1int-${_gen1int_sha256}.tar.gz
  )

FetchContent_GetProperties(gen1int_sources)

set(PARENT_MODULE_DIR ${CMAKE_Fortran_MODULE_DIRECTORY} CACHE PATH "")

if(NOT gen1int_sources_POPULATED)
  FetchContent_Populate(gen1int_sources)

  add_subdirectory(
    ${gen1int_sources_SOURCE_DIR}
    ${gen1int_sources_BINARY_DIR}
    )
endif()

target_compile_definitions(gen1int
  PRIVATE
    BUILD_GEN1INT_LSDALTON
    VAR_LSDALTON
  )

target_link_libraries(lsdalton
  PUBLIC
    gen1int_interface
  )
