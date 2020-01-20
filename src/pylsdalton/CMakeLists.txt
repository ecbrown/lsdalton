# Call CFFI to generate bindings source file _pylsdalton.c
add_custom_command(
  OUTPUT
    ${PROJECT_BINARY_DIR}/generated/_pylsdalton.c
  COMMAND
    ${Python_EXECUTABLE} ${CMAKE_CURRENT_LIST_DIR}/cffi_pylsdalton_builder.py
  MAIN_DEPENDENCY
    ${CMAKE_CURRENT_LIST_DIR}/cffi_pylsdalton_builder.py
  DEPENDS
    ${CMAKE_CURRENT_LIST_DIR}/pylsdalton.f90
    ${CMAKE_CURRENT_LIST_DIR}/pylsdalton.h
  WORKING_DIRECTORY
    ${PROJECT_BINARY_DIR}/generated
  )

add_custom_target(
  pylsdalton-builder
  ALL
  DEPENDS
    ${PROJECT_BINARY_DIR}/generated/_pylsdalton.c
  )

Python_add_library(_pylsdalton
  MODULE
    pylsdalton.f90
    ${PROJECT_BINARY_DIR}/generated/_pylsdalton.c
  )

add_dependencies(_pylsdalton pylsdalton-builder)

# generate pylsdalton_export.h
include(GenerateExportHeader)
generate_export_header(_pylsdalton
  BASE_NAME pylsdalton
  )

set_property(
  SOURCE
    ${CMAKE_CURRENT_LIST_DIR}/pylsdalton.f90
  APPEND_STRING
  PROPERTY
    COMPILE_FLAGS
      "${_LSDALTON_Fortran_FLAGS} ${_LSDALTON_Fortran_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

set_property(
  SOURCE
    ${PROJECT_BINARY_DIR}/generated/_pylsdalton.c
  APPEND_STRING
  PROPERTY
    COMPILE_FLAGS
      "${_LSDALTON_C_FLAGS} ${_LSDALTON_C_FLAGS_${CMAKE_BUILD_TYPE}}"
  )

target_include_directories(_pylsdalton
  PRIVATE
    ${CMAKE_CURRENT_LIST_DIR}  # where lsdalton_py.h lives
    ${CMAKE_CURRENT_BINARY_DIR}  # where lsdalton_py_export.h lives
  )

target_link_libraries(_pylsdalton
  PUBLIC
    lsdalton
  )

# RPATH fixing
file(RELATIVE_PATH _rel ${CMAKE_INSTALL_PREFIX}/${PYMOD_INSTALL_FULLDIR} ${CMAKE_INSTALL_PREFIX})
if(APPLE)
  set(pylsdalton_RPATH "@loader_path/${_rel}")
else()
  set(pylsdalton_RPATH "\$ORIGIN/${_rel}")
endif()

# List of Python files around the compiled extension
list(APPEND _pys
  ${CMAKE_CURRENT_SOURCE_DIR}/__init__.py
  ${CMAKE_CURRENT_SOURCE_DIR}/numpy_utils.py
  ${CMAKE_CURRENT_SOURCE_DIR}/shim.py
  )

file(TO_NATIVE_PATH "lib/${PYMOD_INSTALL_LIBDIR}/pylsdalton" PYMOD_INSTALL_FULLDIR)
set_target_properties(_pylsdalton
  PROPERTIES
    SUFFIX "${Python_MODULE_EXTENSION}"
    MACOSX_RPATH ON
    SKIP_BUILD_RPATH OFF
    BUILD_WITH_INSTALL_RPATH OFF
    INSTALL_RPATH "${pylsdalton_RPATH}${CMAKE_INSTALL_LIBDIR}"
    INSTALL_RPATH_USE_LINK_PATH ON
    LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}
    RESOURCE "${_pys}"
    LINKER_LANGUAGE Fortran
  )

# Create symlinks into build tree
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR})
foreach(_py IN LISTS _pys)
  get_filename_component(__py ${_py} NAME)
  file(
    CREATE_LINK
      ${_py}
      ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/${__py}
    SYMBOLIC
    )
endforeach()

install(
  TARGETS
    _pylsdalton
  LIBRARY
    DESTINATION ${PYMOD_INSTALL_FULLDIR}/lib
  RUNTIME
    DESTINATION ${PYMOD_INSTALL_FULLDIR}/lib
  RESOURCE
    DESTINATION ${PYMOD_INSTALL_FULLDIR}
  )
