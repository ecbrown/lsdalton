/* CFFI would issue warning with pragma once */
#ifndef LSDALTON_PY_H_INCLUDED
#define LSDALTON_PY_H_INCLUDED

#ifndef LSDALTON_PY_API
#include "lsdalton_export.h"
#define LSDALTON_PY_API LSDALTON_PY_EXPORT
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* struct lsdalton_context;
 typedef struct account_context account_context_t; */

LSDALTON_PY_API
void lspy_create();

LSDALTON_PY_API
void lspy_destroy();

LSDALTON_PY_API
int lspy_natoms();

LSDALTON_PY_API
int lspy_nbasis();

LSDALTON_PY_API
int lspy_nelectrons();

LSDALTON_PY_API
void lspy_overlap_matrix(double* S, int nbasis);

LSDALTON_PY_API
void lspy_kinetic_energy_matrix(double* k, int nbasis);

LSDALTON_PY_API
void lspy_nuclear_electron_attraction_matrix(double* h, int nbasis);

LSDALTON_PY_API
void lspy_coulomb_matrix(double* J, double* D, int nbasis, int ndmat);

LSDALTON_PY_API
void lspy_exchange_matrix(double* K, double* D, int nbasis, int ndmat);

LSDALTON_PY_API
void lspy_exchange_correlation_matrix(double* X, double* D, int nbasis, int ndmat, double* EXC, int testElectrons);

LSDALTON_PY_API
void lspy_fock_matrix(double* F, double* D, int nbasis, int ndmat, int testElectrons);

LSDALTON_PY_API
void lspy_diagonalize(double* C, double* E, double* H, double* S, int nbasis);

#ifdef __cplusplus
}
#endif

#endif /* LSDALTON_PY_H_INCLUDED */
