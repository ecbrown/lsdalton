from pathlib import Path

import pytest


@pytest.fixture(scope="session")
def dal(tmp_path_factory):
    dal = """**GENERAL
.TIME
.PSFUN
**WAVE FUNCTIONS
.DFT
B3LYP
*END OF INPUT
"""

    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    p = (tmp / "LSDALTON.INP").resolve()
    with p.open("w") as dal_file:
        dal_file.write(dal)
    return p


@pytest.fixture(scope="session")
def mol(tmp_path_factory):
    mol = """BASIS
STO-3G Aux=3-21G


Atomtypes=2    Charge=0   Nosymmetry Angstrom
Charge=3.00   Atoms=1
Li    0.0000000    0.0000000   -0.0613836
Charge=1.00   Atoms=1
H     0.7756707    0.0000000    0.4871008
"""

    tmp = tmp_path_factory.mktemp(basename="tmp_lspy")
    p = (tmp / "MOLECULE.INP").resolve()
    with p.open("w") as mol_file:
        mol_file.write(mol)
    return p
