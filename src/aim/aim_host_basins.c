/* Copyright (C) 2026 Eric C. Brown */
/*
 * In-process AIM bridge of LSDalton (AIM_DIRECT).
 *
 * Builds an aim wavefunction from the exported primitives and orbitals, searches
 * the critical points and integrates the zero-flux basins with
 * aim_integrate_density_basins. Results are returned to the Fortran caller and,
 * when a project path is given, appended to the AIM-H5 export.
 *
 * The library gives one row per density maximum, not one per atom, and the
 * atom_index of such a row is its row number. The rows are matched to the
 * nuclei by their centres here, and every row that belongs to no nucleus is
 * returned beside them.
 *
 * Every nucleus needs a density maximum of its own within 0.3 bohr (AIM
 * CONVENTIONS.md, K3). A nucleus is a centre with atomic_number > 0 and a
 * positive charge; ghost centres are none. A nucleus without one gets no
 * basin, so the call returns AIM_HOST_REFUSED and gives no table.
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define HOST_NUCLEUS_RADIUS 0.3   /* bohr */
#define AIM_HOST_REFUSED (-101)   /* outside the library's status codes */

static double host_distance(const double *a, const double *b)
{
    return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

/* The number of nuclei without a maximum of their own, or AIM_ERR_NOMEM. The maxima are the (3,-3) points of the
 * critical-point search; nuclei and maxima are matched one to one, nearest pair first. gap_out[4a] is -1 for a centre
 * that needs nothing, else the distance to the nearest listed maximum (-2 when none is listed), followed by its
 * position. */
static int32_t host_nuclei_without_maximum(
    int32_t nat, const int32_t *atomic_number, const double *atomic_Z, const double *atom_xyz,
    int32_t n_cps, const aim_cp *cps, double *gap_out)
{
    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(*owns));
    int32_t *taken = (int32_t *)calloc((size_t)n_cps + 1u, sizeof(*taken));
    if (!owns || !taken) {
        free(owns);
        free(taken);
        return AIM_ERR_NOMEM;
    }
    for (;;) {
        double best = HOST_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_i = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
            for (int32_t i = 0; i < n_cps; ++i) {
                if (taken[i] || cps[i].type != AIM_CP_ATTRACTOR) continue;
                double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_i = i; }
            }
        }
        if (best_a < 0) break;
        owns[best_a] = 1;
        taken[best_i] = 1;
    }
    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        double *gap = &gap_out[4 * a];
        gap[0] = -1.0;
        gap[1] = gap[2] = gap[3] = 0.0;
        if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
        ++missing;
        gap[0] = -2.0;
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            double d = host_distance(cps[i].xyz, &atom_xyz[3 * a]);
            if (gap[0] < 0.0 || d < gap[0]) {
                gap[0] = d;
                memcpy(&gap[1], cps[i].xyz, 3u * sizeof(double));
            }
        }
    }
    free(owns);
    free(taken);
    return missing;
}

/* Which atom each row of the integration belongs to (-1: none). Only a row that carries a nuclear charge can be the
 * basin of a nucleus; its centre is that nucleus, or the maximum beside it. Nuclei and rows are matched one to one,
 * nearest pair first. Returns the number of nuclei left without a row, or AIM_ERR_NOMEM; those get gap_out[4a] = -3. */
static int32_t host_match_rows(
    int32_t nat, const int32_t *atomic_number, const double *atomic_Z, const double *atom_xyz,
    int32_t n_rows, const aim_atom_result *rows, int32_t *row_atom_out, double *gap_out)
{
    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(*owns));
    if (!owns) return AIM_ERR_NOMEM;
    for (int32_t b = 0; b < n_rows; ++b) row_atom_out[b] = -1;
    for (;;) {
        double best = HOST_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_b = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
            for (int32_t b = 0; b < n_rows; ++b) {
                if (row_atom_out[b] >= 0 || !(rows[b].nuclear_charge > 0.0)) continue;
                double d = host_distance(rows[b].center, &atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_b = b; }
            }
        }
        if (best_a < 0) break;
        owns[best_a] = 1;
        row_atom_out[best_b] = best_a;
    }
    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (owns[a] || atomic_number[a] <= 0 || !(atomic_Z[a] > 0.0)) continue;
        ++missing;
        gap_out[4 * a] = -3.0;
    }
    free(owns);
    return missing;
}

/* Quadrature of the basin integration. The defaults are the library's own.
 * LSDALTON_AIM_TOL_N (electrons, positive) and LSDALTON_AIM_MAX_RAYS (flow-ray
 * refinement budget, 0 = initial adaptive mesh only) override them for a run. */
#define LSDALTON_AIM_TOL_N_DEFAULT 5.0e-5
#define LSDALTON_AIM_MAX_RAYS_DEFAULT 400000

static int32_t lsdalton_aim_env_i64(const char *name, int64_t lo, int64_t hi, int64_t fallback, int64_t *out)
{
    const char *setting = getenv(name);
    if (!setting || !setting[0]) {
        *out = fallback;
        return AIM_OK;
    }
    errno = 0;
    char *end = NULL;
    long long parsed = strtoll(setting, &end, 10);
    if (errno != 0 || end == setting || *end != '\0' || parsed < lo || parsed > hi) return AIM_ERR_ARG;
    *out = (int64_t)parsed;
    return AIM_OK;
}

static int32_t lsdalton_aim_env_f64(const char *name, double fallback, double *out)
{
    const char *setting = getenv(name);
    if (!setting || !setting[0]) {
        *out = fallback;
        return AIM_OK;
    }
    errno = 0;
    char *end = NULL;
    double parsed = strtod(setting, &end);
    if (errno != 0 || end == setting || *end != '\0' || !isfinite(parsed) || !(parsed > 0.0)) return AIM_ERR_ARG;
    *out = parsed;
    return AIM_OK;
}

/* A positive count from the caller is used as given; otherwise AIM_TEST_THREAD_COUNT, so a campaign can cap the pool.
 * With neither, the result stays at the request and the library uses every processor it finds. */
static int32_t lsdalton_aim_resolve_threads(int32_t requested, int32_t *resolved_out)
{
    if (!resolved_out) return AIM_ERR_ARG;
    if (requested > 0) {
        *resolved_out = requested;
        return AIM_OK;
    }
    int64_t from_env = 0;
    int32_t rc = lsdalton_aim_env_i64("AIM_TEST_THREAD_COUNT", 1, INT32_MAX, 0, &from_env);
    if (rc != AIM_OK) return rc;
    *resolved_out = from_env > 0 ? (int32_t)from_env : requested;
    return AIM_OK;
}

/* row_capacity >= n_atoms + 16 rows: the basins of the integration, row_atom_out[b] naming the atom of row b (0-based)
 * or -1 for a maximum that belongs to no nucleus, row_center_out[3b] its centre. On AIM_HOST_REFUSED no rows are
 * returned and nucleus_gap_out [4 * n_atoms] says which nuclei have no maximum of their own. */
int32_t lsdalton_aim_run_direct(
    int32_t n_atoms,
    const int32_t *atomic_number,   /* [n_atoms], 0 for a ghost centre */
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
    int32_t n_basis_shell_records,
    int32_t n_basis_shell_primitives,
    const int32_t *basis_shell_centers_1based,
    const int32_t *basis_shell_l,
    const int32_t *basis_shell_cart,
    const int32_t *basis_shell_group,
    const int32_t *basis_shell_coeffs_normalized,
    const int32_t *basis_shell_prim_off,
    const double *basis_shell_exps,
    const double *basis_shell_coeffs,
    int32_t n_threads,
    const char *h5_path_opt,
    int32_t *counts_nbrc_out4,
    int32_t *euler_out,
    double *sum_N_out,
    double *closure_residual_out,
    double *max_abs_L_out,
    int32_t *n_unconverged_out,
    int32_t row_capacity,
    int32_t *n_rows_out,
    int32_t *row_atom_out,
    double *row_center_out,
    double *out_N,
    double *out_q,
    double *out_G,
    double *out_L,
    double *out_vol,
    double *nucleus_gap_out)
{
    if (n_atoms <= 0 || n_prims <= 0 || n_mo <= 0 ||
        !atomic_number || !nuclear_charges || !atom_xyz || !prim_centers_1based ||
        !prim_types || !prim_lxyz || !prim_exps || !mo_occ || !mo_prim ||
        row_capacity < n_atoms + 16 || !n_rows_out || !row_atom_out || !row_center_out ||
        !out_N || !out_q || !out_G || !out_L || !out_vol || !nucleus_gap_out) {
        return AIM_ERR_ARG;
    }
    *n_rows_out = 0;
    for (int32_t a = 0; a < n_atoms; ++a) nucleus_gap_out[4 * a] = -1.0;
    if (n_basis_shell_records < 0 || n_basis_shell_primitives < 0 ||
        ((n_basis_shell_records == 0) != (n_basis_shell_primitives == 0)) ||
        (n_basis_shell_records > 0 &&
         (!basis_shell_centers_1based || !basis_shell_l || !basis_shell_cart || !basis_shell_group ||
          !basis_shell_coeffs_normalized || !basis_shell_prim_off || !basis_shell_exps || !basis_shell_coeffs))) {
        return AIM_ERR_ARG;
    }
    if (n_unconverged_out) *n_unconverged_out = 0;

    double tol_N = LSDALTON_AIM_TOL_N_DEFAULT;
    int64_t max_rays = LSDALTON_AIM_MAX_RAYS_DEFAULT;
    int32_t env_rc = lsdalton_aim_env_f64("LSDALTON_AIM_TOL_N", LSDALTON_AIM_TOL_N_DEFAULT, &tol_N);
    if (env_rc == AIM_OK) {
        env_rc = lsdalton_aim_env_i64("LSDALTON_AIM_MAX_RAYS", 0, INT64_MAX, LSDALTON_AIM_MAX_RAYS_DEFAULT, &max_rays);
    }
    if (env_rc != AIM_OK) return env_rc;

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

    if (n_basis_shell_records > 0) {
        int32_t *shell_ctr0 = (int32_t *)calloc((size_t)n_basis_shell_records, sizeof(int32_t));
        if (!shell_ctr0) {
            aim_wfn_destroy(wfn);
            return AIM_ERR_NOMEM;
        }
        for (int32_t i = 0; i < n_basis_shell_records; ++i) {
            if (basis_shell_centers_1based[i] < 1 || basis_shell_centers_1based[i] > n_atoms) {
                free(shell_ctr0);
                aim_wfn_destroy(wfn);
                return AIM_ERR_ARG;
            }
            shell_ctr0[i] = basis_shell_centers_1based[i] - 1;
        }
        aim_wfn_basis_shells shell_view = {
            n_basis_shell_records, n_basis_shell_primitives, shell_ctr0, basis_shell_l,
            basis_shell_cart, basis_shell_group, basis_shell_coeffs_normalized,
            basis_shell_prim_off, basis_shell_exps, basis_shell_coeffs
        };
        int32_t shell_rc = aim_wfn_set_basis_shells(wfn, &shell_view);
        free(shell_ctr0);
        if (shell_rc != AIM_OK) {
            aim_wfn_destroy(wfn);
            return shell_rc;
        }
    }

    int32_t resolved_threads = n_threads;
    int32_t thread_rc = lsdalton_aim_resolve_threads(n_threads, &resolved_threads);
    if (thread_rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        return thread_rc;
    }

    /* The first argument of aim_ctx_create is the executor (AIM_EXEC_*), not the linear-algebra tier. */
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, resolved_threads);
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

    int32_t missing = host_nuclei_without_maximum(n_atoms, atomic_number, nuclear_charges, atom_xyz, n_cps, cps,
                                                  nucleus_gap_out);
    if (missing != 0) {
        free(cps);
        free(basins);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        return missing < 0 ? missing : AIM_HOST_REFUSED;
    }

    aim_density_basins_report brep;
    memset(&brep, 0, sizeof(brep));
    int32_t rc = aim_integrate_density_basins(
        ctx, wfn, NULL, tol_N, max_rays, max_basins, basins, NULL, &brep);

    if (sum_N_out) *sum_N_out = brep.sum_N;
    if (closure_residual_out) *closure_residual_out = brep.closure_residual;
    if (max_abs_L_out) *max_abs_L_out = brep.max_abs_L;
    if (n_unconverged_out) *n_unconverged_out = brep.n_unconverged_basins;

    /* AIM_ERR_CONVERGE still carries raw results: return them, but never persist them as a converged table. */
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        int32_t count = (brep.n_basins < max_basins) ? brep.n_basins : max_basins;
        /* the integration searches and claims on its own: a nucleus it gave no basin is refused as well */
        missing = host_match_rows(n_atoms, atomic_number, nuclear_charges, atom_xyz, count, basins, row_atom_out,
                                  nucleus_gap_out);
        if (missing != 0 || (brep.status_flags & AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR)) {
            rc = missing < 0 ? missing : AIM_HOST_REFUSED;
        } else {
            *n_rows_out = count;
            for (int32_t b = 0; b < count; ++b) {
                memcpy(&row_center_out[3 * b], basins[b].center, 3u * sizeof(double));
                out_N[b] = basins[b].N;
                out_q[b] = basins[b].q;
                out_G[b] = basins[b].G;
                out_L[b] = basins[b].L;
                out_vol[b] = basins[b].volume;
                basins[b].atom_index = row_atom_out[b];
            }
#ifdef AIM_HAVE_HDF5
            if (h5_path_opt && h5_path_opt[0]) {
                (void)aim_h5_write_topology(h5_path_opt, n_cps, cps, &brep.search);
                if (rc == AIM_OK) (void)aim_h5_write_basins(h5_path_opt, count, basins, NULL, 0);
            }
#else
            (void)h5_path_opt;
#endif
        }
    }

    free(cps);
    free(basins);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    return rc;
}
