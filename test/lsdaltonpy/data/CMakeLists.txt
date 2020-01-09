file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/../data)
foreach(_f
    density.npy
    ERI_2.npy
    ERI_3.npy
    ERI_4.npy
    EXC.npy
    Fock.npy
    XC.npy
    coulomb.npy
    density.npy
    energies.npy
    exchange.npy
    hamiltonian.npy
    kinetic.npy
    metric.npy
    nucel.npy
    overlap.npy
  )
  file(
    CREATE_LINK
      ${CMAKE_CURRENT_LIST_DIR}/${_f}
      ${PROJECT_BINARY_DIR}/${PYMOD_INSTALL_FULLDIR}/../data/${_f}
    SYMBOLIC
    )
endforeach()

