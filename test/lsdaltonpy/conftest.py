import pytest

from lsdaltonpy import sample_dal, sample_mol, create, destroy


@pytest.fixture(scope="session")
def lspy_instance(tmp_path_factory):
    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    dal = sample_dal(tmp)
    mol = sample_mol(tmp)
    create(dalfile=dal, molfile=mol)
    yield dal, mol
    destroy()

@pytest.fixture(scope="session")
def dal(tmp_path_factory):
    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    return sample_dal(tmp)


@pytest.fixture(scope="session")
def mol(tmp_path_factory):
    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    return sample_mol(tmp)
