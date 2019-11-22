from subprocess import check_output
from cffi import FFI
import os
import sys
import numpy as np
from configparser import ConfigParser
from pathlib import Path


def get_lib_handle(definitions, header_file, library_file):
    ffi = FFI()
    command = ['cc', '-E'] + definitions + [header_file]
    interface = check_output(command).decode('utf-8')

    # remove possible \r characters on windows which
    # would confuse cdef
    _interface = [l.strip('\r') for l in interface.split('\n')]

    ffi.cdef('\n'.join(_interface))
    lib = ffi.dlopen(library_file)
    return lib

def numpy_mat1_routine(routine, N):
    ffi = FFI()
    numpy_mat = np.zeros(shape=(N,N), dtype=np.float64)
    M = ffi.cast("double *", numpy_mat.ctypes.data)
    routine(M, N)
    return numpy_mat

def numpy_matn_routine(routine, Dmat, N, nmat, *args):
    ffi = FFI()
    numpy_mat = np.zeros(shape=(nmat, N, N), dtype=np.float64)
    M = ffi.cast("double *", numpy_mat.ctypes.data)
    D = ffi.cast("double *", Dmat.ctypes.data)
    routine(M, D, N, nmat, *args)
    return numpy_mat

def numpy_XC_matrix(routine, Dmat, N, nmat, testElectrons):
    ffi = FFI()
    numpy_mat = np.zeros(shape=(nmat, N, N), dtype=np.float64)
    XC_energy = np.zeros(shape=(nmat), dtype=np.float64)
    M = ffi.cast("double *", numpy_mat.ctypes.data)
    D = ffi.cast("double *", Dmat.ctypes.data)
    EXC = ffi.cast("double *", XC_energy.ctypes.data)
    routine(M, D, N, nmat, EXC, testElectrons)
    return numpy_mat, XC_energy;

def numpy_diagonalize(routine, Hmat, Smat, N):
    ffi = FFI()
    MOs = np.zeros(shape=(N, N), dtype=np.float64)
    energies = np.zeros(shape=(N), dtype=np.float64)
    H = ffi.cast("double *", Hmat.ctypes.data)
    S = ffi.cast("double *", Smat.ctypes.data)
    CMO = ffi.cast("double *", MOs.ctypes.data)
    E = ffi.cast("double *", energies.ctypes.data)

    routine(CMO, E, H, S, N)
    return MOs, energies;


# this interface requires the header file and library file
# and these can be either provided by interface_file_names.cfg
# in the same path as this file
# or if this is not found then using environment variables
_this_path = Path(os.path.dirname(os.path.realpath(__file__)))
_cfg_file = _this_path / 'interface_file_names.cfg'
if _cfg_file.exists():
    config = ConfigParser()
    config.read(_cfg_file)
    header_file_name = config.get('configuration', 'header_file_name')
    _header_file = _this_path / 'include' /  header_file_name
    _header_file = str(_header_file)
    library_file_name = config.get('configuration', 'library_file_name')
    _library_file = _this_path / 'lib' / library_file_name
    _library_file = str(_library_file)
else:
    _header_file = os.getenv('LSDALTON_PY_HEADER_FILE')
    assert _header_file is not None
    _library_file = os.getenv('LSDALTON_PY_LIBRARY_FILE')
    assert _library_file is not None

_lib = get_lib_handle(definitions=['-DLSDALTON_PY_API=', '-DLSDALTON_PY_NOINCLUDE'],
                      header_file=_header_file,
                      library_file=_library_file)


# we change names to obtain a more pythonic API
create           = _lib.lspy_create
destroy          = _lib.lspy_destroy
number_atoms     = _lib.lspy_natoms
number_basis     = _lib.lspy_nbasis
number_electrons = _lib.lspy_nelectrons

def overlap_matrix(N):
    return numpy_mat1_routine(_lib.lspy_overlap_matrix, N)

def kinetic_energy_matrix(N):
    return numpy_mat1_routine(_lib.lspy_kinetic_energy_matrix, N)

def nuclear_electron_attraction_matrix(N):
    return numpy_mat1_routine(_lib.lspy_nuclear_electron_attraction_matrix, N)

def coulomb_matrix(Dmat, N, nmat):
    return numpy_matn_routine(_lib.lspy_coulomb_matrix, Dmat, N, nmat)

def exchange_matrix(Dmat, N, nmat):
    return numpy_matn_routine(_lib.lspy_exchange_matrix, Dmat, N, nmat)

def exchange_correlation_matrix(Dmat, N, nmat, testElectrons = True):
    return numpy_XC_matrix(_lib.lspy_exchange_correlation_matrix, Dmat, N, nmat, testElectrons)

def fock_matrix(Dmat, N, nmat, testElectrons = True):
    return numpy_matn_routine(_lib.lspy_fock_matrix, Dmat, N, nmat, testElectrons)

def diagonalize(Hmat, Smat, N):
    return numpy_diagonalize(_lib.lspy_diagonalize, Hmat, Smat, N)

__all__ = [
    '__version__',
    'create',
    'destroy',
    'number_atoms',
    'number_basis',
    'number_electrons'
    'overlap_matrix'
    'kinetic_energy_matrix'
    'nuclear_electron_attraction_matrix'
    'coulomb_matrix'
    'exchange_matrix'
    'exchange_correlation_matrix'
    'fock_matric'
]
