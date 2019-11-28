add_lsdalton_pytest(
  NAME
    lsdaltonpy_integrals
  FILE
    test_integrals.py
  LABELS
    "ContinuousIntegration"
  )

add_lsdalton_pytest(
  NAME
    lsdaltonpy_scf
  FILE
    test_scf.py
  LABELS
    "ContinuousIntegration"
  )

file(
  CREATE_LINK
    ${CMAKE_CURRENT_SOURCE_DIR}/conftest.py
    ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/../conftest.py
  SYMBOLIC
  )

add_subdirectory(data)

install(
  FILES
    conftest.py
  DESTINATION
    ${PYMOD_INSTALL_FULLDIR}/..
  )

install(
  DIRECTORY
    data
  DESTINATION
    ${PYMOD_INSTALL_FULLDIR}/..
  )
