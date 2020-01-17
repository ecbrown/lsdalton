add_library(xcfun_host
  OBJECT
    ${CMAKE_CURRENT_LIST_DIR}/xcfun_host.F90
  )

target_compile_options(xcfun_host
  PRIVATE
    "${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(xcfun_host
  PUBLIC
    lsutil
  )

target_link_libraries(lsdalton
  PUBLIC
    xcfun_host
  )

if(ENABLE_XCFUN)
  find_package(XCFun CONFIG QUIET)
  if(TARGET XCFun::xcfun)
    get_property(_loc TARGET XCFun::xcfun PROPERTY LOCATION)
    message(STATUS "Found XCFun: ${_loc} (found version ${XCFun_VERSION})")
    set(_xcfun_fortran_source ${XCFun_Fortran_MODULE_DIRS}/XCFun/xcfun.F90)
  else()
    message(STATUS "Suitable XCFun could not be located. Fetching and building!")
    include(FetchContent)
    FetchContent_Declare(xcfun_sources
      QUIET
      URL
        https://github.com/dftlibs/xcfun/archive/v2.0.0a1.tar.gz
      )

    FetchContent_GetProperties(xcfun_sources)

    set(CMAKE_INSTALL_PREFIX ${CMAKE_BINARY_DIR}/external)
    set(CMAKE_BUILD_TYPE ${CMAKE_BUILD_TYPE})
    set(CMAKE_C_COMPILER ${CMAKE_C_COMPILER})
    set(CMAKE_CXX_COMPILER ${CMAKE_CXX_COMPILER})
    set(ENABLE_TESTALL FALSE CACHE BOOL "")
    set(ENABLE_64BIT_INTEGERS ${ENABLE_64BIT_INTEGERS} CACHE BOOL "")
    set(XCFun_XC_MAX_ORDER 6 CACHE BOOL "")  # TODO Maybe as a user-facing option?
    set(STATIC_LIBRARY_ONLY TRUE CACHE BOOL "")

    if(NOT xcfun_sources_POPULATED)
      FetchContent_Populate(xcfun_sources)

      add_subdirectory(
        ${xcfun_sources_SOURCE_DIR}
        ${xcfun_sources_BINARY_DIR}
        )
    endif()
    set(_xcfun_fortran_source ${xcfun_sources_SOURCE_DIR}/api/xcfun.F90)
  endif()

  target_sources(xcfun_host
    PRIVATE
      ${_xcfun_fortran_source}
    )
  unset(_xcfun_fortran_source)

  target_link_libraries(xcfun_host
    PUBLIC
      XCFun::xcfun
    )
endif()

