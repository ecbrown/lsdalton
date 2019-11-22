add_library(lsdaltonpy SHARED python_wrapper.F90)
target_link_libraries(lsdaltonpy lsdalton)
set_target_properties(lsdaltonpy
  PROPERTIES
    POSITION_INDEPENDENT_CODE 1
  )


# define tests
add_test(
  NAME
  lsdaltonpy_integrals
  COMMAND
    ${CMAKE_COMMAND} -E env LSDALTON_PY_MODULE_PATH=${CMAKE_CURRENT_SOURCE_DIR}/..
                            LSDALTON_PY_HEADER_FILE=${CMAKE_CURRENT_SOURCE_DIR}/lsdalton_py.h
                            LSDALTON_PY_LIBRARY_FILE=$<TARGET_FILE:lsdaltonpy>
    ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_integrals.py
   )
set_tests_properties(lsdaltonpy_integrals
   PROPERTIES
   LABELS "lsdaltonpy;ContinuousIntegration"
    )

add_test(
  NAME
  lsdaltonpy_scf
  COMMAND
    ${CMAKE_COMMAND} -E env LSDALTON_PY_MODULE_PATH=${CMAKE_CURRENT_SOURCE_DIR}/..
                            LSDALTON_PY_HEADER_FILE=${CMAKE_CURRENT_SOURCE_DIR}/lsdalton_py.h
                            LSDALTON_PY_LIBRARY_FILE=$<TARGET_FILE:lsdaltonpy>
    ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_scf.py
   ) 
set_tests_properties(lsdaltonpy_scf
   PROPERTIES
   LABELS "lsdaltonpy;ContinuousIntegration"
    )

enable_testing()
