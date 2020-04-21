import logging
from pathlib import Path

import numpy as np

from ._pylsdalton import ffi, lib
from .numpy_utils import *


def version():
    return ffi.string(lib.dalton_version()).decode("ascii")


@ffi.def_extern()
def logger(message: str, level: int = logging.ERROR) -> None:
    """A primitive front-end to the logging module.

    Parameters
    ----------
    message : str
      Message to log to Python.
    level : int
      Logging level. Valid values correspond with those defined by the `logging` module.
      Default: logging.ERROR (40)
      See: https://docs.python.org/3.7/library/logging.html#logging-levels

    Notes
    -----
    """
    msg = ffi.string(message).decode("ascii")
    if level == logging.DEBUG:
        logging.debug(msg)
    elif level == logging.INFO:
        logging.info(msg)
    elif level == logging.WARNING:
        logging.warning(msg)
    elif level == logging.ERROR:
        logging.error(msg)
    else:
        logging.critical(msg)


def sample_dal(where=Path.cwd()):
    """Create a sample LSDALTON.INP file.

    Parameters
    ----------
    where : str or Path
      Where to write the file, default to the current directory.
    """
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
    """Create a sample MOLECULE.INP file.

    Parameters
    ----------
    where : str or Path
      Where to write the file, default to the current directory.
    """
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


def create(dalfile="LSDALTON.INP", molfile="MOLECULE.INP"):
    """Create an LSDALTON instance.

    Parameters
    ----------
    dalfile : str or Path
      Full path to the LSDALTON.INP file, default to the current directory.
    molfile : str or Path
      Full path to the MOLECULE.INP file, default to the current directory.
    """

    logging_format = "[%(asctime)s %(levelname)s process %(process)d] %(message)s"
    logging.basicConfig(
        format=logging_format, datefmt="%Y-%m-%d %I:%M:%S %p", level=logging.INFO
    )

    dalfile = Path(dalfile).resolve()
    if not dalfile.is_file():
        raise RuntimeError(f"{dalfile} does not exist!")

    molfile = Path(molfile).resolve()
    if not molfile.is_file():
        raise RuntimeError(f"{molfile} does not exist!")

    dal = ffi.new("char[]", str(dalfile).encode("ascii"))
    mol = ffi.new("char[]", str(molfile).encode("ascii"))
    lib.pylsd_create(dal, len(dal), mol, len(mol))


def destroy():
    """Destroy the LSDALTON instance."""
    lib.pylsd_destroy()


def number_atoms():
    """Number of atoms."""
    return lib.pylsd_natoms()


def number_basis():
    """Number of regular basis functions."""
    return lib.pylsd_nbasis()


def number_aux():
    """Number of auxiliary basis functions."""
    return lib.pylsd_nauxbasis()


def number_electrons():
    """Number of electrons."""
    return lib.pylsd_nelectrons()


def overlap_matrix():
    """Calculates the overlap matrix.

    Returns
    -------
    S : np.array
      The overlap matrix.
    """
    return numpy_mat1_routine(lib.pylsd_overlap_matrix)


def kinetic_energy_matrix():
    """Calculates the kinetic energy matrix.

    Returns
    -------
    T : np.array
      The kinetic energy matrix.
    """
    return numpy_mat1_routine(lib.pylsd_kinetic_energy_matrix)


def nuclear_electron_attraction_matrix():
    """Calculates the nuclear-electron attraction matrix.

    Returns
    -------
    V : np.array
      The nuclear-electron attraction matrix.
    """
    return numpy_mat1_routine(lib.pylsd_nuclear_electron_attraction_matrix)


def coulomb_matrix(Dmat):
    """Calculates the Coulomb matrix.

    Parameters
    ----------
    Dmat : np.array
      The AO density matrices.

    Returns
    -------
    J : np.array
      The Coulomb matrices.
    """
    return numpy_matn_routine(lib.pylsd_coulomb_matrix, Dmat)


def exchange_matrix(Dmat, dsym=True, testElectrons=True):
    """Calculates the exchange matrix.

    Parameters
    ----------
    Dmat : np.array
      The AO density matrices.
    dsym : bool
      Whether all density matrices are symmetric. Default: True.
    testElectrons : bool
      Whether to test that the electron density integrates to the number of
      electrons or not. Default: True.

    Returns
    -------
    K : np.array
      The exchange matrices.
    """
    return numpy_matn_routine(lib.pylsd_exchange_matrix, Dmat, dsym, testElectrons)


def exchange_correlation_matrix(Dmat, testElectrons=True):
    """Calculates the exchange-correlation matrix and energy.

    Parameters
    ----------
    Dmat : np.array
      The AO density matrices.
    testElectrons : bool
      Whether to test that the electron density integrates to the number of
      electrons or not. Default: True.

    Returns
    -------
    K : np.array
      The exchange-correlation matrices.
    E_XC : np.array
      A vector of exchange-correlation energies.
    """
    return numpy_XC_matrix(lib.pylsd_exchange_correlation_matrix, Dmat, testElectrons)


def fock_matrix(Dmat, testElectrons=True):
    """Calculates the Fock/Kohn-Sham matrix.

    Parameters
    ----------
    Dmat : np.array
      The AO density matrices.
    testElectrons : bool
      Whether to test that the electron density integrates to the number of
      electrons or not. Default: True.

    Returns
    -------
    F : np.array
      The Fock matrices.
    """
    return numpy_matn_routine(lib.pylsd_fock_matrix, Dmat, testElectrons)


def diagonalize(Hmat, Smat):
    r"""Solves the secular equations
    .. math::
       \mathbf{H}\mathbf{C} = \mathbf{S}\mathbf{C}\epsilon

    Parameters
    ----------
    Hmat : np.array
      The AO-basis Hamiltonian matrix.
    Smat : np.array
      The AO-basis metric matrix, e.g. AO overlap matrix.

    Returns
    -------
    E : np.array
      The orbital energies :math:`\epsilon`.
    CMO : np.array
      The molecular orbital coefficients :math:`\mathbf{C}`.

    Notes
    -----
    Using this function is equivalent to:

    .. code-block:: python

       from scipy.linalg import eigh
       E, CMO = eigh(a=Hmat, b=Smat)
       CMO = np.transpose(CMO)
    """
    return numpy_diagonalize(lib.pylsd_diagonalize, Hmat, Smat)


def diagonal_density(Hmat, Smat):
    r"""Solves the secular equations
    .. math::
       \mathbf{H}\mathbf{C} = \mathbf{S}\mathbf{C}\epsilon
       
       and constructs the AO density matrix from
    .. math::
       \mathbf{D} = \mathbf{C}\mathbf{C}^T


    Parameters
    ----------
    Hmat : np.array
      The AO-basis Hamiltonian matrix.
    Smat : np.array
      The AO-basis metric matrix, e.g. AO overlap matrix.

    Returns
    -------
    Dmat : np.array
      The AO density matrix

    Notes
    -----
    Using this function is equivalent to:

    .. code-block:: python

       from scipy.linalg import eigh
       E, CMO = eigh(a=Hmat, b=Smat)
       CMO_occ = CMO[0:nocc,:]
       Dmat = np.transpose(CMO_occ)*CMO_occ
    """
    return numpy_diagonal_density(lib.pylsd_diagonal_density, Hmat, Smat)


def eri(specs):
    r"""Calculates electron-repulsion integrals.
    .. math::
       g_{ijkl} = \int\mathrm{d}\mathbf{r}\int\mathrm{d}\mathbf{r}^{\prime}
                  \chi_{i}(\mathbf{r})\chi_{j}(\mathbf{r}^\prime)
                  g(\mathbf{r},\mathbf{r}^\prime)
                  \chi_{k}(\mathbf{r})\chi_{l}(\mathbf{r}^\prime)

    Parameters
    ----------
    specs : str
      A 5-character string with the specification for AO basis and operator to use.

    Returns
    -------
    eris : np.array
      The electron-repulsion integral tensor.

    Notes
    -----
    The first 4 characters in the `specs` input parameter give the AO basis to
    use for the 4 basis functions: :math:`\chi_{i}`, :math:`\chi_{j}`,
    :math:`\chi_{k}`, and :math:`\chi_{l}`. Valid values are:
      * R for regular AO basis
      * D for auxiliary AO basis (for RI)
      * E for empty AO basis (i.e. for 2- and 3-center ERIs)
      * N for nuclei

    The last character in the `specs` string gives the operator to use:
    :math:`g(\mathbf{r}, \mathbf{r}^\prime)`. Valid values are:
      * C for Coulomb, :math:`g(\mathbf{r}, \mathbf{r}^\prime) = \frac{1}{|\mathbf{r} - \mathbf{r}^\prime|}`
      * G for Gaussian geminal, g
      * F geminal divided by the Coulomb operator g/r12
      * D double communtator [[T,g],g]
      * 2 Gaussian geminal operator squared g^2
    """
    dims = [1, 1, 1, 1, 1]
    for i in range(4):
        if specs[i] == "R":
            dims[i] = lib.pylsd_nbasis()
        elif specs[i] == "D":
            dims[i] = lib.pylsd_nauxbasis()
        elif specs[i] == "E":
            dims[i] = int(1)
        elif specs[i] == "N":
            dims[i] = lib.pylsd_natom()
        else:
            raise TypeError("Unknown AO specifier ", specs[i])

    if specs[4] not in "CGFD2":
        raise TypeError("Unknown operator specifier ", specs[4])

    eris = np.zeros(shape=tuple(dims), dtype=np.float64)
    dim = ffi.new("int[5]", dims)
    spec = ffi.new("char[5]", specs.encode("ascii"))
    eri_ptr = ffi.from_buffer("double*", eris, require_writable=True)
    lib.pylsd_eri(eri_ptr, dim, spec)
    return eris
