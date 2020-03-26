add_library(lspcm
  OBJECT
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_config.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_utils.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_write.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_integrals.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_scf.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_linrsp.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_precision.f90
  )

target_compile_options(lspcm
  PRIVATE
    "${LSDALTON_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(lspcm
  PUBLIC
    lsutil
    LSint
  )

find_package(PCMSolver CONFIG QUIET COMPONENTS static)
if(TARGET PCMSolver::pcm)
  get_property(_loc TARGET PCMSolver::pcm PROPERTY LOCATION)
  message(STATUS "Found PCMSolver: ${_loc} (found version ${PCMSolver_VERSION})")
else()
  message(STATUS "Suitable PCMSolver could not be located. Fetching and building!")
  include(FetchContent)
  FetchContent_Declare(pcmsolver_sources
    QUIET
    URL
      https://github.com/PCMSolver/pcmsolver/archive/v1.2.3.tar.gz
    PATCH_COMMAND
      patch -p1 < ${CMAKE_CURRENT_LIST_DIR}/pcmsolver.patch
    )

  FetchContent_GetProperties(pcmsolver_sources)

  set(BOOST_INCLUDEDIR ${BOOST_INCLUDEDIR})
  set(BOOST_LIBRARYDIR ${BOOST_LIBRARYDIR})
  set(ENABLE_TESTS FALSE CACHE BOOL "")
  set(PYTHON_INTERPRETER ${Python_EXECUTABLE})
  set(ENABLE_CXX11_SUPPORT TRUE CACHE BOOL "")
  set(ENABLE_LOGGER FALSE CACHE BOOL "")
  set(ENABLE_TIMER FALSE CACHE BOOL "")
  set(BUILD_STANDALONE FALSE CACHE BOOL "")
  set(ENABLE_GENERIC FALSE CACHE BOOL "")
  set(ENABLE_OPENMP FALSE CACHE BOOL "")
  set(STATIC_LIBRARY_ONLY TRUE CACHE BOOL "")
  set(CMAKE_INSTALL_LIBDIR ${CMAKE_INSTALL_LIBDIR})

  if(NOT pcmsolver_sources_POPULATED)
    FetchContent_Populate(pcmsolver_sources)

    add_subdirectory(
      ${pcmsolver_sources_SOURCE_DIR}
      ${pcmsolver_sources_BINARY_DIR}
      )
  endif()
endif()

target_sources(lspcm
  PRIVATE
    ${PCMSolver_Fortran_SOURCES}
  )

target_link_libraries(lspcm
  PUBLIC
    PCMSolver::pcm
  )

target_link_libraries(SolverUtilities
  PUBLIC
    lspcm
  )

target_link_libraries(lsdalton
  PUBLIC
    lspcm
  )
