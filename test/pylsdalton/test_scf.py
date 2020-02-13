import pathlib

import numpy as np
import pytest
from scipy.linalg import eigh

import pylsdalton as pylsd


def test_diagonalize(shared_datadir, pylsd_instance):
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

    nocc = pylsd.number_electrons()//2
    # Diagonalize using LSDALTON
    energies, CMO = pylsd.diagonalize(hamiltonian, metric)
    # Diagonalize using scipy.linalg.eigh
    energies_, CMO_ = eigh(a=hamiltonian, b=metric, check_finite=False)
    # Transpose eigenvector matrix obtained with SciPy
    CMO_ = np.transpose(CMO_)

    # Create density matrix
    density = np.einsum("ki,kj->ij", CMO[0:nocc,:], CMO[0:nocc,:])
    density_ = np.einsum("ki,kj->ij", CMO_[0:nocc,:], CMO_[0:nocc,:])
    density__ = pylsd.diagonal_density(hamiltonian, metric)

    energies = energies
    assert energies == pytest.approx(ref_E)
    # Cross-check with SciPy eigh
    assert energies_ == pytest.approx(ref_E)
    assert energies_ == pytest.approx(energies)

    assert density == pytest.approx(ref_density)
    assert density_ == pytest.approx(density)
    assert density__ == pytest.approx(density)
