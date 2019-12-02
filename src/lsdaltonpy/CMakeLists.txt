add_library(lsdaltonpy
  SHARED
    python_wrapper.f90
  )

target_compile_options(lsdaltonpy
  PRIVATE
    "${CMAKE_Fortran_FLAGS};${LSDALTON_Fortran_FLAGS};${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE}};${LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_link_libraries(lsdaltonpy
  PUBLIC
    lsdalton
  )

# RPATH fixing
file(RELATIVE_PATH _rel ${CMAKE_INSTALL_PREFIX}/${PYMOD_INSTALL_FULLDIR} ${CMAKE_INSTALL_PREFIX})
if(APPLE)
  set(lsdaltonpy_RPATH "@loader_path/${_rel}")
else()
  set(lsdaltonpy_RPATH "\$ORIGIN/${_rel}")
endif()

# generate lsdalton_py_export.h
include(GenerateExportHeader)
generate_export_header(lsdaltonpy
  BASE_NAME lsdalton_py
  )

file(
  GENERATE OUTPUT ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/interface_file_names.cfg
  INPUT ${CMAKE_CURRENT_SOURCE_DIR}/interface_file_names.cfg.in
  )

set_target_properties(lsdaltonpy
  PROPERTIES
    PREFIX "${PYTHON_MODULE_PREFIX}"
    SUFFIX "${PYTHON_MODULE_EXTENSION}"
    MACOSX_RPATH ON
    SKIP_BUILD_RPATH OFF
    BUILD_WITH_INSTALL_RPATH OFF
    INSTALL_RPATH "${lsdaltonpy_RPATH}${CMAKE_INSTALL_LIBDIR}"
    INSTALL_RPATH_USE_LINK_PATH ON
    LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/lib
    PUBLIC_HEADER "lsdalton_py.h;${CMAKE_CURRENT_BINARY_DIR}/lsdalton_py_export.h"
    RESOURCE "${CMAKE_CURRENT_SOURCE_DIR}/__init__.py;${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/interface_file_names.cfg"
  )

# Create symlinks into build tree
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR})
file(
  CREATE_LINK
    ${CMAKE_CURRENT_SOURCE_DIR}/__init__.py
    ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/__init__.py
  SYMBOLIC
  )

file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/${CMAKE_INSTALL_INCLUDEDIR})
foreach(_h
  ${CMAKE_CURRENT_SOURCE_DIR}/lsdalton_py.h
  ${CMAKE_CURRENT_BINARY_DIR}/lsdalton_py_export.h
  )
  get_filename_component(__h ${_h} NAME)
  file(
    CREATE_LINK
      ${_h}
      ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/${CMAKE_INSTALL_INCLUDEDIR}/${__h}
    SYMBOLIC
    )
endforeach()

install(
  TARGETS
    lsdaltonpy
  LIBRARY
    DESTINATION ${PYMOD_INSTALL_FULLDIR}/lib
  RUNTIME
    DESTINATION ${PYMOD_INSTALL_FULLDIR}/lib
  PUBLIC_HEADER
    DESTINATION ${PYMOD_INSTALL_FULLDIR}/${CMAKE_INSTALL_INCLUDEDIR}
  RESOURCE
    DESTINATION ${PYMOD_INSTALL_FULLDIR}
  )
