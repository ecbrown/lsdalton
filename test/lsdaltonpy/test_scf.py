import pathlib

import numpy as np
from scipy.linalg import eigh
import pytest

import lsdaltonpy as lspy


def test_diagonalize(shared_datadir, dal, mol):
    hamiltonian = np.load(
        pathlib.Path(shared_datadir / "hamiltonian.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    metric = np.load(
        pathlib.Path(shared_datadir / "metric.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    ref_CMO = np.load(
        pathlib.Path(shared_datadir / "CMO.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    ref_E = np.load(
        pathlib.Path(shared_datadir / "energies.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    lspy.create(dal, mol)

    # Diagonalize using LSDALTON
    energies, CMO = lspy.diagonalize(hamiltonian, metric)
    # Diagonalize using scipy.linalg.eigh
    energies_, CMO_ = eigh(a=hamiltonian, b=metric, check_finite=False)
    # Transpose eigenvector matrix obtained with SciPy
    CMO_ = np.transpose(CMO_)

    assert energies == pytest.approx(ref_E)
    # Cross-check with SciPy eigh
    assert energies_ == pytest.approx(ref_E)
    assert energies_ == pytest.approx(energies)

    assert CMO == pytest.approx(ref_CMO)
    # Cross-check with SciPy eigh
    assert CMO_ == pytest.approx(ref_CMO)
    assert CMO_ == pytest.approx(CMO)

    lspy.destroy()
