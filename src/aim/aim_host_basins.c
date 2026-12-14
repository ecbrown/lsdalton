/* Copyright (C) 2026 Eric Brown */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int32_t lsdalton_aim_run_direct(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t n_prims,
    const int32_t *prim_centers_1based,
    const int32_t *prim_types,
    const int32_t *prim_lxyz,
    const double *prim_exps,
    int32_t n_mo,
    const double *mo_occ,
    const double *mo_prim,
    int32_t n_threads,
    const char *h5_path_opt,
    int32_t *counts_nbrc_out4,
    int32_t *euler_out,
    double *sum_N_out,
    double *closure_residual_out,
    double *max_abs_L_out,
    double *out_N,
    double *out_q,
    double *out_G,
    double *out_L,
    double *out_vol)
{
    if (n_atoms <= 0 || n_prims <= 0 || n_mo <= 0 ||
        !nuclear_charges || !atom_xyz || !prim_centers_1based ||
        !prim_types || !prim_lxyz || !prim_exps || !mo_occ || !mo_prim) {
        return AIM_ERR_ARG;
    }

    int32_t *ctr0 = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    if (!ctr0) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < n_prims; ++i) {
        ctr0[i] = prim_centers_1based[i] - 1;
    }

    double ortho_err = 0.0;
    int32_t perm_rep = 0;
    int32_t wfn_rc = AIM_OK;
    aim_wfn *wfn = aim_wfn_create_raw_prims(
        n_atoms, nuclear_charges, atom_xyz,
        n_prims, ctr0, prim_types, prim_lxyz, prim_exps,
        n_mo, mo_occ, mo_prim, NULL, 1,
        &ortho_err, &perm_rep, &wfn_rc);
    free(ctr0);
    if (!wfn || wfn_rc != AIM_OK) {
        if (wfn) aim_wfn_destroy(wfn);
        return (wfn_rc != AIM_OK) ? wfn_rc : AIM_ERR_PARSE;
    }

    aim_ctx *ctx = aim_ctx_create(AIM_LINALG_INTERNAL, n_threads);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }

    int32_t max_cps = 32 * n_atoms + 64;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    int32_t max_basins = n_atoms + 16;
    aim_atom_result *basins = (aim_atom_result *)calloc((size_t)max_basins, sizeof(aim_atom_result));
    if (!cps || !basins) {
        free(cps);
        free(basins);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }

    int32_t nbrc[4] = {0, 0, 0, 0};
    int32_t euler = 0;
    int32_t n_cps = aim_find_critical_points(ctx, wfn, max_cps, cps, nbrc, &euler);
    if (n_cps < 0) {
        free(cps);
        free(basins);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        return n_cps;
    }
    if (counts_nbrc_out4) {
        for (int i = 0; i < 4; ++i) counts_nbrc_out4[i] = nbrc[i];
    }
    if (euler_out) *euler_out = euler;

    aim_density_basins_report brep;
    memset(&brep, 0, sizeof(brep));
    int32_t rc = aim_integrate_density_basins(
        ctx, wfn, NULL, 32, 64, 1.0e-4, 0, max_basins, basins, NULL, &brep);

    if (sum_N_out) *sum_N_out = brep.sum_N;
    if (closure_residual_out) *closure_residual_out = brep.closure_residual;
    if (max_abs_L_out) *max_abs_L_out = brep.max_abs_L;

    if (rc == AIM_OK) {
        int32_t count = (brep.n_basins < n_atoms) ? brep.n_basins : n_atoms;
        for (int32_t a = 0; a < count; ++a) {
            if (out_N) out_N[a] = basins[a].N;
            if (out_q) out_q[a] = basins[a].q;
            if (out_G) out_G[a] = basins[a].G;
            if (out_L) out_L[a] = basins[a].L;
            if (out_vol) out_vol[a] = basins[a].volume;
        }
#ifdef AIM_HAVE_HDF5
        if (h5_path_opt && h5_path_opt[0]) {
            (void)aim_h5_write_topology(h5_path_opt, n_cps, cps, &brep.search);
            (void)aim_h5_write_basins(h5_path_opt, count, basins, NULL, 0);
        }
#else
        (void)h5_path_opt;
#endif
    }

    free(cps);
    free(basins);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    return rc;
}
