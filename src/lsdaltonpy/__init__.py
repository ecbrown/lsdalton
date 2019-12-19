import os
from configparser import ConfigParser
from pathlib import Path
from subprocess import check_output

import numpy as np
from cffi import FFI


def get_lib_handle(definitions, header_file, library_file):
    ffi = FFI()
    command = ["cc", "-E"] + definitions + [header_file]
    interface = check_output(command).decode("utf-8")

    # remove possible \r characters on windows which
    # would confuse cdef
    _interface = [l.strip("\r") for l in interface.split("\n")]

    ffi.cdef("\n".join(_interface))
    lib = ffi.dlopen(library_file)
    return lib


# this interface requires the header file and library file
# and these can be either provided by interface_file_names.cfg
# in the same path as this file
# or if this is not found then using environment variables
_this_path = Path(os.path.dirname(__file__))
_cfg_file = _this_path / "interface_file_names.cfg"
if _cfg_file.is_file():
    config = ConfigParser()
    config.read(_cfg_file)
    header_file_name = config.get("configuration", "header_file_name")
    _header_file = (_this_path / "include" / header_file_name).resolve()
    _header_file = str(_header_file)
    library_file_name = config.get("configuration", "library_file_name")
    _library_file = (_this_path / "lib" / library_file_name).resolve()
    _library_file = str(_library_file)
else:
    _header_file = os.getenv("LSDALTON_PY_HEADER_FILE")
    _library_file = os.getenv("LSDALTON_PY_LIBRARY_FILE")

if _header_file is None:
    err_msg = "lsdalton_py.h header file NOT found\nPlease define LSDALTON_PY_HEADER_FILE env-var to provide its location"
    raise ImportError(err_msg)

if _library_file is None:
    err_msg = "lsdaltonpy library NOT found\nPlease define LSDALTON_PY_LIBRARY_FILE env-var to provide its location"
    raise ImportError(err_msg)

_lib = get_lib_handle(
    definitions=["-DLSDALTON_PY_API=", "-DLSDALTON_PY_NOINCLUDE"],
    header_file=_header_file,
    library_file=_library_file,
)


def sample_dal(where=Path.cwd()):
    dal = """**GENERAL
.TIME
.PSFUN
**WAVE FUNCTIONS
.DFT
B3LYP
*END OF INPUT
"""
    if not isinstance(where, Path):
        where = Path(where)

    p = (where / "LSDALTON.INP").resolve()
    with p.open("w") as dal_file:
        dal_file.write(dal)
    return p


def sample_mol(where=Path.cwd()):
    mol = """BASIS
STO-3G Aux=3-21G


Atomtypes=2    Charge=0   Nosymmetry Angstrom
Charge=3.00   Atoms=1
Li    0.0000000    0.0000000   -0.0613836
Charge=1.00   Atoms=1
H     0.7756707    0.0000000    0.4871008
"""

    if not isinstance(where, Path):
        where = Path(where)

    p = (where / "MOLECULE.INP").resolve()
    with p.open("w") as mol_file:
        mol_file.write(mol)
    return p


def numpy_mat1_routine(routine):
    ffi = FFI()
    N = _lib.lspy_nbasis()
    mat = np.zeros(shape=(N, N), dtype=np.float64)
    pmat = ffi.from_buffer("double*", mat, require_writable=True)
    routine(pmat, N)
    return mat


def numpy_matn_routine(routine, Dmat, *args):
    ffi = FFI()
    N = _lib.lspy_nbasis()
    nmat = 1
    if len(Dmat.shape) == 3:
        nmat = Dmat.shape[0]
    pDmat = ffi.from_buffer("double*", Dmat)

    mat = np.zeros(shape=(nmat, N, N), dtype=np.float64)
    pmat = ffi.from_buffer("double*", mat, require_writable=True)
    routine(pmat, pDmat, N, nmat, *args)
    return mat


def numpy_XC_matrix(routine, Dmat, testElectrons):
    ffi = FFI()
    N = _lib.lspy_nbasis()
    nmat = 1
    if len(Dmat.shape) == 3:
        nmat = Dmat.shape[0]
    pDmat = ffi.from_buffer("double*", Dmat)

    mat = np.zeros(shape=(nmat, N, N), dtype=np.float64)
    pmat = ffi.from_buffer("double*", mat, require_writable=True)

    XC_energy = np.zeros(shape=nmat, dtype=np.float64)
    pXC = ffi.from_buffer("double*", XC_energy, require_writable=True)

    routine(pmat, pDmat, N, nmat, pXC, testElectrons)
    return mat, XC_energy


def numpy_diagonalize(routine, Hmat, Smat):
    ffi = FFI()
    N = _lib.lspy_nbasis()
    pH = ffi.from_buffer("double*", Hmat)
    pS = ffi.from_buffer("double*", Smat)
    MOs = np.zeros(shape=(N, N), dtype=np.float64)
    pMOs = ffi.from_buffer("double*", MOs, require_writable=True)
    energies = np.zeros(shape=(N), dtype=np.float64)
    pE = ffi.from_buffer("double*", energies, require_writable=True)
    routine(pMOs, pE, pH, pS, N)
    return MOs, energies


def create(dalfile="LSDALTON.INP", molfile="MOLECULE.INP"):
    """Create an LSDALTON instance.

    Parameters
    ----------
    dalfile : str or Path
      Full path to the LSDALTON.INP file, default to the current directory.
    molfile : str or Path
      Full path to the MOLECULE.INP file, default to the current directory.
    """
    ffi = FFI()
    dalfile = Path(dalfile).resolve()
    if not dalfile.is_file():
        raise RuntimeError(f"{dalfile} does not exist!")

    molfile = Path(molfile).resolve()
    if not molfile.is_file():
        raise RuntimeError(f"{molfile} does not exist!")

    dal = ffi.new("char[]", str(dalfile).encode("ascii"))
    mol = ffi.new("char[]", str(molfile).encode("ascii"))
    _lib.lspy_create(dal, len(dal), mol, len(mol))


destroy = _lib.lspy_destroy
number_atoms = _lib.lspy_natoms
number_basis = _lib.lspy_nbasis
number_aux = _lib.lspy_nauxbasis
number_electrons = _lib.lspy_nelectrons


def overlap_matrix():
    """Calculates the overlap matrix. N is the number of AO basis functions"""
    return numpy_mat1_routine(_lib.lspy_overlap_matrix)


def kinetic_energy_matrix():
    """Calculates the kinetic-energy matrix. N is the number of AO basis functions"""
    return numpy_mat1_routine(_lib.lspy_kinetic_energy_matrix)


def nuclear_electron_attraction_matrix():
    """Calculates the nuclear-electron attraction matrix. N is the number of AO basis functions"""
    return numpy_mat1_routine(_lib.lspy_nuclear_electron_attraction_matrix)


def coulomb_matrix(Dmat):
    """Calculates the Coulomb matrix:
           Dmat is the AO density matrix, numpy array
    """
    return numpy_matn_routine(_lib.lspy_coulomb_matrix, Dmat)


def exchange_matrix(Dmat, dsym=True, testElectrons=True):
    """Calculates the exchange matrix:
           Dmat is the AO density matrix, numpy array
    """
    return numpy_matn_routine(_lib.lspy_exchange_matrix, Dmat, dsym, testElectrons)


def exchange_correlation_matrix(Dmat, testElectrons=True):
    """Calculates the exchange-correlation matrix and energy:
           Dmat is the AO density matrix, numpy array
           testElectrons specifies whether we should test that the electron density integrates 
                         to the number of electrons or not
    """
    return numpy_XC_matrix(_lib.lspy_exchange_correlation_matrix, Dmat, testElectrons)


def fock_matrix(Dmat, testElectrons=True):
    """Calculates the Fock/Kohn-Sham matrix and energy:
           Dmat is the AO density matrix, numpy array
           testElectrons specifies whether we should test that the electron density integrates 
                         to the number of electrons or not
    """
    return numpy_matn_routine(_lib.lspy_fock_matrix, Dmat, testElectrons)


def diagonalize(Hmat, Smat):
    """Solves the secular equations
           Hmat C = E Smat C
       and returns the MOs C and the orbital energies E
           Hmat is the AO hamiltonian matrix, numpy array
           Smat is the AO metrix matrix, numpy array, eg. AO overlap matrix
    """
    return numpy_diagonalize(_lib.lspy_diagonalize, Hmat, Smat)


def eri(specs):
    """Calculates electron-repulsion integrals
       specs 1-4, specify the 4 AOs:  R regular AO
                                      D auxiliary AO (for RI)
                                      E empty AO (ie. for 2- or 3-center ERIS),
                                      N nuclei
             5, specify the operator: C Coulomb 1/r12
                                      G gaussian geminal g
                                      F geminal divided by the Coulomb operator g/r12
                                      D double communtator [[T,g],g]
                                      2 Gaussian geminal operator squared g^2
    """
    ffi = FFI()
    dims = [1, 1, 1, 1, 1]
    for i in range(4):
        if specs[i] == "R":
            dims[i] = _lib.lspy_nbasis()
        elif specs[i] == "D":
            dims[i] = _lib.lspy_nauxbasis()
        elif specs[i] == "E":
            dims[i] = int(1)
        elif specs[i] == "N":
            dims[i] = _lib.lspy_natom()
        else:
            raise TypeError("unkown AO specifier ", specs[i])
    if specs[4] not in "CGFD2":
        raise TypeError("unkown operator specifier ", specs[4])
    eris = np.zeros(shape=tuple(dims), dtype=np.float64)
    dim = ffi.new("int[5]", dims)
    spec = ffi.new("char[5]", specs.encode("ascii"))
    eri_ptr = ffi.from_buffer("double*", eris, require_writable=True)
    _lib.lspy_eri(eri_ptr, dim, spec)
    return eris


__all__ = [
    "__version__",
    "create",
    "destroy",
    "number_atoms",
    "number_basis",
    "number_aux",
    "number_electrons"
    "overlap_matrix"
    "kinetic_energy_matrix"
    "nuclear_electron_attraction_matrix"
    "coulomb_matrix"
    "exchange_matrix"
    "exchange_correlation_matrix"
    "fock_matrix"
    "eri",
    "sample_dal",
    "sample_mol",
]
