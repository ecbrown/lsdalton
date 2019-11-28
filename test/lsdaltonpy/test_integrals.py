import pathlib

import numpy as np
import pytest

import lsdaltonpy as lspy


def test_dimensions(dal, mol):
    lspy.create(dal, mol)
    natoms = lspy.number_atoms()
    nbasis = lspy.number_basis()
    nelectron = lspy.number_electrons()
    lspy.destroy()

    assert nbasis == 6
    assert natoms == 2
    assert nelectron == 4


def test_overlap(shared_datadir, dal, mol):
    lspy.create(dal, mol)
    overlap = lspy.overlap_matrix()
    lspy.destroy()

    ref_S = np.load(
        pathlib.Path(shared_datadir / "overlap.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    assert overlap == pytest.approx(ref_S)


def test_kinetic(shared_datadir, dal, mol):
    lspy.create(dal, mol)
    kinetic = lspy.kinetic_energy_matrix()
    lspy.destroy()

    ref_T = np.load(
        pathlib.Path(shared_datadir / "kinetic.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    assert kinetic == pytest.approx(ref_T)


def test_nucel(shared_datadir, dal, mol):
    lspy.create(dal, mol)
    nucel = lspy.nuclear_electron_attraction_matrix()
    lspy.destroy()

    ref_VNe = np.load(
        pathlib.Path(shared_datadir / "nucel.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert nucel == pytest.approx(ref_VNe)


def test_coulomb(shared_datadir, dal, mol):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    lspy.create(dal, mol)
    coulomb = lspy.coulomb_matrix(density)
    lspy.destroy()

    ref_J = np.load(
        pathlib.Path(shared_datadir / "coulomb.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert coulomb == pytest.approx(ref_J)


def test_exchange(shared_datadir, dal, mol):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    lspy.create(dal, mol)
    exchange = lspy.exchange_matrix(density)
    lspy.destroy()

    ref_K = np.load(
        pathlib.Path(shared_datadir / "exchange.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert exchange == pytest.approx(ref_K)


def test_XC(shared_datadir, dal, mol):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    lspy.create(dal, mol)
    XC, EXC = lspy.exchange_correlation_matrix(density, testElectrons=False)
    lspy.destroy()

    ref_XC = np.load(
        pathlib.Path(shared_datadir / "XC.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    ref_E = np.load(
        pathlib.Path(shared_datadir / "EXC.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert XC == pytest.approx(ref_XC)
    assert EXC == pytest.approx(ref_E)


def test_Fock(shared_datadir, dal, mol):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    lspy.create(dal, mol)
    fock = lspy.fock_matrix(density, testElectrons=False)
    lspy.destroy()

    ref_F = np.load(
        pathlib.Path(shared_datadir / "Fock.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert fock == pytest.approx(ref_F)


@pytest.mark.parametrize(
    "specs,ref",
    [("RRRRC", "ERI_4.npy"), ("DERRC", "ERI_3.npy"), ("DEDEC", "ERI_2.npy")],
    ids=["4_index", "3_index", "2_index"],
)
def test_eri(shared_datadir, dal, mol, specs, ref):
    lspy.create(dal, mol)
    eri = lspy.eri(specs)
    lspy.destroy()

    reference = np.load(
        pathlib.Path(shared_datadir / ref).resolve(), mmap_mode="r", allow_pickle=False
    )
    assert eri == pytest.approx(reference)
