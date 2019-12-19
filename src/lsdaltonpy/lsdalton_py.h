/* CFFI would issue warning with pragma once */
#ifndef LSDALTON_PY_H_INCLUDED
#define LSDALTON_PY_H_INCLUDED

// This gives us bool as a type in C
#include <stdbool.h>

#ifndef LSDALTON_PY_API
#include "lsdalton_py_export.h"
#define LSDALTON_PY_API LSDALTON_PY_EXPORT
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* struct lsdalton_context;
 typedef struct account_context account_context_t; */

LSDALTON_PY_API
void lspy_create(const char *dalfile, int len_dalfile, const char *molfile,
                 int len_molfile);

LSDALTON_PY_API
void lspy_destroy();

LSDALTON_PY_API
int lspy_natoms();

LSDALTON_PY_API
int lspy_nbasis();

LSDALTON_PY_API
int lspy_nelectrons();

LSDALTON_PY_API
int lspy_nauxbasis();

LSDALTON_PY_API
void lspy_overlap_matrix(double *S, int nbasis);

LSDALTON_PY_API
void lspy_kinetic_energy_matrix(double *k, int nbasis);

LSDALTON_PY_API
void lspy_nuclear_electron_attraction_matrix(double *h, int nbasis);

LSDALTON_PY_API
void lspy_coulomb_matrix(double *J, const double *D, int nbasis, int ndmat);

LSDALTON_PY_API
void lspy_exchange_matrix(double *K, const double *D, int nbasis, int ndmat,
                          bool dsym, bool testElectrons);

LSDALTON_PY_API
void lspy_exchange_correlation_matrix(double *X, const double *D, int nbasis,
                                      int ndmat, double *EXC,
                                      bool testElectrons);

LSDALTON_PY_API
void lspy_fock_matrix(double *F, const double *D, int nbasis, int ndmat,
                      bool testElectrons);

LSDALTON_PY_API
void lspy_diagonalize(double *C, double *E, const double *H, const double *S,
                      int nbasis);

LSDALTON_PY_API
void lspy_eri(double *eri, const int *dims, const char spec[5]);

#ifdef __cplusplus
}
#endif

#endif /* LSDALTON_PY_H_INCLUDED */
