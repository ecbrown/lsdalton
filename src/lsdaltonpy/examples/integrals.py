import os
import sys
import numpy as np
from cffi import FFI
sys.path.append(os.getenv('LSDALTON_PY_MODULE_PATH'))
import lsdaltonpy # isort: skip

dal = '''**GENERAL
.TIME
.PSFUN
**WAVE FUNCTIONS
.DFT
B3LYP
*END OF INPUT
'''

mol = '''BASIS
STO-3G


Atomtypes=2    Charge=0   Nosymmetry Angstrom
Charge=3.00   Atoms=1
Li    0.0000000    0.0000000   -0.0613836 
Charge=1.00   Atoms=1
H     0.7756707    0.0000000    0.4871008 
'''

with open("LSDALTON.INP", "w") as dal_file:
    dal_file.write(dal)

with open("MOLECULE.INP", "w") as mol_file:
    mol_file.write(mol)

lsdaltonpy.create()

natoms = lsdaltonpy.number_atoms()
nbasis = lsdaltonpy.number_basis()
nelectron = lsdaltonpy.number_electrons()
nocc = nelectron/int(2)

print("---dimensions: Atoms = ", lsdaltonpy.number_atoms(), " nBasis = ", nbasis, " nElectrons =", lsdaltonpy.number_electrons())
print("---number of occupied orbitals", nocc)

#LSDalton calls to 1-electron matrices
overlap = lsdaltonpy.overlap_matrix(nbasis)
kinetic = lsdaltonpy.kinetic_energy_matrix(nbasis)
nucel = lsdaltonpy.nuclear_electron_attraction_matrix(nbasis)
oneel = np.add(kinetic, nucel)

#H1 start guess
CMO, orbital_energies = lsdaltonpy.diagonalize(oneel, overlap, nbasis)
occ_mos = CMO[0:int(nocc)-1,:]
density = np.matmul(np.transpose(occ_mos), occ_mos)


print("---core-nucleous oribtal energies", orbital_energies)
print("---number of occupied electrons", nocc)
print("---homo energy", orbital_energies[int(nocc)-1])
print("---lumo energy", orbital_energies[int(nocc)])
print("---MOs")
print(CMO)

print("---H1DIAG density")
print(density)
trace = 2.0*np.trace(np.matmul(density, np.transpose(overlap)))
print("--trace(DS) electrons", trace)


#LSDalton calls to 2-electron matrices
coulomb = lsdaltonpy.coulomb_matrix(density, nbasis, 1)
exchange = lsdaltonpy.exchange_matrix(density, nbasis, 1)
exchange_correlation, XC_energy = lsdaltonpy.exchange_correlation_matrix(density, nbasis, 1, testElectrons = False)

fock = oneel + np.multiply(2.0, coulomb) + exchange + exchange_correlation

print("---XC energy")
print(XC_energy)
print("---overlap")
print(overlap)
print("---kinetic")
print(kinetic)
print("---nucel")
print(nucel)
print("---oneel")
print(oneel)
print("---coulomb")
print(coulomb)
print("---exchange")
print(exchange)
print("---exchange-correlation")
print(exchange_correlation)
print("---fock")
print(fock)
#

#Full fock matrix in one LSDalton call
ffock = lsdaltonpy.fock_matrix(density, nbasis, 1, testElectrons = False)
print("---ffock")
print(ffock)

print("---diff")
print(ffock - fock)

lsdaltonpy.destroy()

#print(lsdaltonpy.number_atoms())

