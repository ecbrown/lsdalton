import numpy as np

from ._pylsdalton import ffi, lib


def numpy_mat1_routine(routine):
    N = lib.pylsd_nbasis()
    mat = np.zeros(shape=(N, N), dtype=np.float64)
    pmat = ffi.from_buffer("double*", mat, require_writable=True)
    routine(pmat, N)
    return mat


def numpy_matn_routine(routine, Dmat, *args):
    N = lib.pylsd_nbasis()
    nmat = 1
    if len(Dmat.shape) == 3:
        nmat = Dmat.shape[0]
    pDmat = ffi.from_buffer("double*", Dmat)

    mat = np.zeros(shape=(nmat, N, N), dtype=np.float64)
    pmat = ffi.from_buffer("double*", mat, require_writable=True)
    routine(pmat, pDmat, N, nmat, *args)
    return mat


def numpy_XC_matrix(routine, Dmat, testElectrons):
    N = lib.pylsd_nbasis()
    nmat = 1
    if len(Dmat.shape) == 3:
        nmat = Dmat.shape[0]
    pDmat = ffi.from_buffer("double*", Dmat)

    mat = np.zeros(shape=(nmat, N, N), dtype=np.float64)
    pmat = ffi.from_buffer("double*", mat, require_writable=True)

    XC_energy = np.zeros(shape=nmat, dtype=np.float64)
    pXC = ffi.from_buffer("double*", XC_energy, require_writable=True)

    routine(pmat, pDmat, N, nmat, pXC, testElectrons)
    return XC_energy, mat


def numpy_diagonalize(routine, Hmat, Smat):
    N = lib.pylsd_nbasis()
    pH = ffi.from_buffer("double*", Hmat)
    pS = ffi.from_buffer("double*", Smat)
    MOs = np.zeros(shape=(N, N), dtype=np.float64)
    pMOs = ffi.from_buffer("double*", MOs, require_writable=True)
    energies = np.zeros(shape=(N), dtype=np.float64)
    pE = ffi.from_buffer("double*", energies, require_writable=True)
    routine(pMOs, pE, pH, pS, N)
    return energies, MOs


def numpy_diagonal_density(routine, Hmat, Smat):
    N = lib.pylsd_nbasis()
    pH = ffi.from_buffer("double*", Hmat)
    pS = ffi.from_buffer("double*", Smat)
    D = np.zeros(shape=(N, N), dtype=np.float64)
    pD = ffi.from_buffer("double*", D, require_writable=True)
    routine(pD, pH, pS, N)
    return D
