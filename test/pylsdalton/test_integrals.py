import pathlib

import numpy as np
import pytest

import pylsdalton as pylsd


def test_dimensions(pylsd_instance):
    natoms = pylsd.number_atoms()
    nbasis = pylsd.number_basis()
    nelectron = pylsd.number_electrons()

    assert nbasis == 6
    assert natoms == 2
    assert nelectron == 4


def test_overlap(shared_datadir, pylsd_instance):
    overlap = pylsd.overlap_matrix()

    ref_S = np.load(
        pathlib.Path(shared_datadir / "overlap.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    assert overlap == pytest.approx(ref_S)


def test_kinetic(shared_datadir, pylsd_instance):
    kinetic = pylsd.kinetic_energy_matrix()

    ref_T = np.load(
        pathlib.Path(shared_datadir / "kinetic.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    assert kinetic == pytest.approx(ref_T)


def test_nucel(shared_datadir, pylsd_instance):
    nucel = pylsd.nuclear_electron_attraction_matrix()

    ref_VNe = np.load(
        pathlib.Path(shared_datadir / "nucel.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert nucel == pytest.approx(ref_VNe)


def test_coulomb(shared_datadir, pylsd_instance):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    coulomb = pylsd.coulomb_matrix(density)

    ref_J = np.load(
        pathlib.Path(shared_datadir / "coulomb.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert coulomb == pytest.approx(ref_J)


def test_exchange(shared_datadir, pylsd_instance):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    exchange = pylsd.exchange_matrix(density)

    ref_K = np.load(
        pathlib.Path(shared_datadir / "exchange.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )
    assert exchange == pytest.approx(ref_K)


def test_XC(shared_datadir, pylsd_instance):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    EXC, XC = pylsd.exchange_correlation_matrix(density, testElectrons=False)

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


def test_Fock(shared_datadir, pylsd_instance):
    density = np.load(
        pathlib.Path(shared_datadir / "density.npy").resolve(),
        mmap_mode="r",
        allow_pickle=False,
    )

    fock = pylsd.fock_matrix(density, testElectrons=False)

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
def test_eri(shared_datadir, pylsd_instance, specs, ref):
    eri = pylsd.eri(specs)

    reference = np.load(
        pathlib.Path(shared_datadir / ref).resolve(), mmap_mode="r", allow_pickle=False
    )
    assert eri == pytest.approx(reference)
