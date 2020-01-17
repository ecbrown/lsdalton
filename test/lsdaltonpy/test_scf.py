import pathlib

import numpy as np
from scipy.linalg import eigh
import pytest

import lsdaltonpy as lspy


def test_diagonalize(shared_datadir, lspy_instance):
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
    ref_density = np.load(
        pathlib.Path(shared_datadir / "density_CMO.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    ref_E = np.load(
        pathlib.Path(shared_datadir / "energies.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    # Diagonalize using LSDALTON
    energies, CMO = lspy.diagonalize(hamiltonian, metric)
    # Diagonalize using scipy.linalg.eigh
    energies_, CMO_ = eigh(a=hamiltonian, b=metric, check_finite=False)
    # Transpose eigenvector matrix obtained with SciPy
    CMO_ = np.transpose(CMO_)


    # Create density matrix
    density = np.matmul(CMO, np.transpose(CMO))
    density_ = np.matmul(CMO_, np.transpose(CMO_))

    energies = energies
    assert energies == pytest.approx(ref_E)
    # Cross-check with SciPy eigh
    assert energies_ == pytest.approx(ref_E)
    assert energies_ == pytest.approx(energies)

    assert density == pytest.approx(ref_density)
    # Cross-check with SciPy eigh
    assert density_ == pytest.approx(ref_density)
    assert density_ == pytest.approx(density)
