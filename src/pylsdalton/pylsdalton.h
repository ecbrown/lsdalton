/* CFFI would issue warning with pragma once */
#ifndef PYLSDALTON_H_INCLUDED
#define PYLSDALTON_H_INCLUDED

// This gives us bool as a type in C
#include <stdbool.h>

#ifndef PYLSDALTON_API
#include "pylsdalton_export.h"
#define PYLSDALTON_API PYLSDALTON_EXPORT
#endif

#ifdef __cplusplus
extern "C" {
#endif

PYLSDALTON_API
const char *dalton_version();

PYLSDALTON_API
void pylsd_create(const char *dalfile, int len_dalfile, const char *molfile,
                 int len_molfile);

PYLSDALTON_API
void pylsd_destroy();

PYLSDALTON_API
int pylsd_natoms();

PYLSDALTON_API
int pylsd_nbasis();

PYLSDALTON_API
int pylsd_nelectrons();

PYLSDALTON_API
int pylsd_nauxbasis();

PYLSDALTON_API
void pylsd_overlap_matrix(double *S, int nbasis);

PYLSDALTON_API
void pylsd_kinetic_energy_matrix(double *k, int nbasis);

PYLSDALTON_API
void pylsd_nuclear_electron_attraction_matrix(double *h, int nbasis);

PYLSDALTON_API
void pylsd_coulomb_matrix(double *J, const double *D, int nbasis, int ndmat);

PYLSDALTON_API
void pylsd_exchange_matrix(double *K, const double *D, int nbasis, int ndmat,
                          bool dsym, bool testElectrons);

PYLSDALTON_API
void pylsd_exchange_correlation_matrix(double *X, const double *D, int nbasis,
                                      int ndmat, double *EXC,
                                      bool testElectrons);

PYLSDALTON_API
void pylsd_fock_matrix(double *F, const double *D, int nbasis, int ndmat,
                      bool testElectrons);

PYLSDALTON_API
void pylsd_diagonalize(double *C, double *E, const double *H, const double *S,
                      int nbasis);

PYLSDALTON_API
void pylsd_diagonal_density(double *D, const double *H, const double *S,
                      int nbasis);

PYLSDALTON_API
void pylsd_eri(double *eri, const int *dims, const char spec[5]);

#ifdef __cplusplus
}
#endif

#endif /* PYLSDALTON_H_INCLUDED */
