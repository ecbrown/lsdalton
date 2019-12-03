import pathlib

import numpy as np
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

    CMO, energies = lspy.diagonalize(hamiltonian, metric)
    assert energies == pytest.approx(ref_E)
    assert CMO == pytest.approx(ref_CMO, , abs=1e-6)

    lspy.destroy()
