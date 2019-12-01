# PCMSolver does not know profile
if(CMAKE_BUILD_TYPE MATCHES "profile")
  set(PCM_BUILD_TYPE "release")
else()
  set(PCM_BUILD_TYPE ${CMAKE_BUILD_TYPE})
endif()

set(ExternalProjectCMakeArgs
  -DCMAKE_BUILD_TYPE=${PCM_BUILD_TYPE}
  -DCMAKE_INSTALL_PREFIX=${PROJECT_BINARY_DIR}/external
  -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
  -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
  -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
  -DBOOST_INCLUDEDIR=${BOOST_INCLUDEDIR}
  -DBOOST_LIBRARYDIR=${BOOST_LIBRARYDIR}
  -DENABLE_64BIT_INTEGERS=${ENABLE_64BIT_INTEGERS}
  -DENABLE_TESTS=OFF
  -DPYTHON_INTERPRETER=${Python_EXECUTABLE}
  -DENABLE_CXX11_SUPPORT=ON
  -DENABLE_LOGGER=OFF
  -DENABLE_TIMER=OFF
  -DBUILD_STANDALONE=OFF
  -DENABLE_GENERIC=OFF
  -DENABLE_OPENMP=OFF
  -DSTATIC_LIBRARY_ONLY=ON
  )

add_external(pcmsolver)
unset(ExternalProjectCMakeArgs)

list(APPEND PCMSOLVER_LIBS
  ${CMAKE_CXX_IMPLICIT_LINK_LIBRARIES}
  ${PROJECT_BINARY_DIR}/external/${CMAKE_INSTALL_LIBDIR}/libpcm.a
  ${CMAKE_CXX_IMPLICIT_LINK_LIBRARIES}
  ${ZLIB_LIBRARIES}
  )

add_library(lspcm
  OBJECT
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_config.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_utils.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_write.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_integrals.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_scf.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_linrsp.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/pcm_precision.f90
    ${PROJECT_SOURCE_DIR}/external/pcmsolver/api/pcmsolver.f90
  )

target_compile_options(lspcm
  PRIVATE
    "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_include_directories(lspcm
  PRIVATE
    ${PROJECT_BINARY_DIR}/external/pcmsolver-build/modules
  )

target_link_libraries(lspcm
  PUBLIC
    lsutil
    LSint
  )

add_dependencies(lspcm pcmsolver)

target_link_libraries(SolverUtilities
  PUBLIC
    lspcm
  )

target_link_libraries(lsdalton
  PUBLIC
    lspcm
    "${PCMSOLVER_LIBS}"
  )

