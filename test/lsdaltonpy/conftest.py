import pytest

from lsdaltonpy import sample_dal, sample_mol


@pytest.fixture(scope="session")
def dal(tmp_path_factory):
    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    return sample_dal(tmp)


@pytest.fixture(scope="session")
def mol(tmp_path_factory):
    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    return sample_mol(tmp)
