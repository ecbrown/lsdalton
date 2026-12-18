/* Copyright (C) 2026 Eric C. Brown */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include <hdf5.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Recursive mutex guarding all HDF5 C library API calls across threads */
static pthread_mutex_t g_aim_h5_mutex;
static pthread_once_t g_aim_h5_once = PTHREAD_ONCE_INIT;

static void aim_h5_init_mutex(void)
{
    pthread_mutexattr_t attr;
    pthread_mutexattr_init(&attr);
    pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
    pthread_mutex_init(&g_aim_h5_mutex, &attr);
    pthread_mutexattr_destroy(&attr);
}

static void aim_h5_lock(void)
{
    pthread_once(&g_aim_h5_once, aim_h5_init_mutex);
    pthread_mutex_lock(&g_aim_h5_mutex);
}

static void aim_h5_unlock(void)
{
    pthread_mutex_unlock(&g_aim_h5_mutex);
}

static int put_str_attr(hid_t obj, const char *name, const char *val)
{
    hid_t sp = H5Screate(H5S_SCALAR);
    hid_t tp = H5Tcopy(H5T_C_S1);
    size_t len = (val && val[0]) ? strlen(val) + 1u : 1u;
    if (sp < 0 || tp < 0) {
        if (sp >= 0) H5Sclose(sp);
        if (tp >= 0) H5Tclose(tp);
        return 0;
    }
    H5Tset_size(tp, len);
    H5Tset_strpad(tp, H5T_STR_NULLTERM);
    H5Tset_cset(tp, H5T_CSET_UTF8);
    hid_t at = H5Acreate2(obj, name, tp, sp, H5P_DEFAULT, H5P_DEFAULT);
    int ok = 0;
    if (at >= 0) {
        ok = (H5Awrite(at, tp, val ? val : "") >= 0);
        H5Aclose(at);
    }
    H5Tclose(tp);
    H5Sclose(sp);
    return ok;
}

static int put_i32_attr(hid_t obj, const char *name, int32_t val)
{
    hid_t sp = H5Screate(H5S_SCALAR);
    if (sp < 0) return 0;
    hid_t at = H5Acreate2(obj, name, H5T_NATIVE_INT32, sp, H5P_DEFAULT, H5P_DEFAULT);
    int ok = 0;
    if (at >= 0) {
        ok = (H5Awrite(at, H5T_NATIVE_INT32, &val) >= 0);
        H5Aclose(at);
    }
    H5Sclose(sp);
    return ok;
}

static int put_scalar(hid_t loc, const char *name, hid_t mem_type, hid_t disk_type, const void *ptr)
{
    hid_t sp = H5Screate(H5S_SCALAR);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, disk_type, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = 0;
    if (ds >= 0) {
        ok = (H5Dwrite(ds, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, ptr) >= 0);
        H5Dclose(ds);
    }
    H5Sclose(sp);
    return ok;
}

static int put_str_scalar(hid_t loc, const char *name, const char *val)
{
    hid_t sp = H5Screate(H5S_SCALAR);
    hid_t tp = H5Tcopy(H5T_C_S1);
    size_t len = (val && val[0]) ? strlen(val) + 1u : 1u;
    if (sp < 0 || tp < 0) {
        if (sp >= 0) H5Sclose(sp);
        if (tp >= 0) H5Tclose(tp);
        return 0;
    }
    H5Tset_size(tp, len);
    H5Tset_strpad(tp, H5T_STR_NULLTERM);
    H5Tset_cset(tp, H5T_CSET_UTF8);
    hid_t ds = H5Dcreate2(loc, name, tp, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = 0;
    if (ds >= 0) {
        ok = (H5Dwrite(ds, tp, H5S_ALL, H5S_ALL, H5P_DEFAULT, val ? val : "") >= 0);
        H5Dclose(ds);
    }
    H5Tclose(tp);
    H5Sclose(sp);
    return ok;
}

static int put_array(hid_t loc, const char *name, int rank, const hsize_t *dims,
                     hid_t mem_type, hid_t disk_type, const void *data)
{
    hid_t sp = H5Screate_simple(rank, dims, NULL);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, disk_type, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = 0;
    if (ds >= 0) {
        ok = (H5Dwrite(ds, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
        H5Dclose(ds);
    }
    H5Sclose(sp);
    return ok;
}

static int put_str_array(hid_t loc, const char *name, hsize_t n, size_t stride, const char *buf)
{
    hsize_t dims[1] = {n};
    hid_t sp = H5Screate_simple(1, dims, NULL);
    hid_t tp = H5Tcopy(H5T_C_S1);
    if (sp < 0 || tp < 0 || stride == 0) {
        if (sp >= 0) H5Sclose(sp);
        if (tp >= 0) H5Tclose(tp);
        return 0;
    }
    H5Tset_size(tp, stride);
    H5Tset_strpad(tp, H5T_STR_NULLTERM);
    H5Tset_cset(tp, H5T_CSET_UTF8);
    hid_t ds = H5Dcreate2(loc, name, tp, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = 0;
    if (ds >= 0) {
        ok = (H5Dwrite(ds, tp, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
        H5Dclose(ds);
    }
    H5Tclose(tp);
    H5Sclose(sp);
    return ok;
}

static hid_t make_group(hid_t parent, const char *name)
{
    return H5Gcreate2(parent, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

int32_t lsdalton_aim_write_h5(
    const char *path,
    const char *title,
    const char *model,
    int32_t n_atoms,
    int32_t n_ao,
    int32_t n_prims,
    int32_t n_mo,
    int32_t n_elec,
    int32_t n_alpha,
    int32_t n_beta,
    int32_t spin_mult,
    int32_t is_unrestricted,
    double net_charge,
    double e_total,
    double e_nuc,
    double e_kin,
    double virial,
    const double *atomic_z_f64,
    const double *nuclear_charges,
    const double *atom_xyz,      /* [n_atoms][3] */
    const char *atom_names_fixed, /* stride 8 */
    const int32_t *prim_centers_1based,
    const int32_t *prim_types,
    const int32_t *prim_lxyz,    /* [n_prims][3] */
    const double *prim_exps,
    const double *mo_occ,
    const double *mo_energy,
    const int32_t *mo_spin,      /* 0=AB, 1=A, 2=B */
    const double *mo_prim,       /* [n_mo][n_prims] */
    const double *t_prim_ao_colmajor, /* Fortran (n_prims, n_ao) */
    const double *s_ao,          /* [n_ao][n_ao] */
    const double *dm1_ao,        /* [n_ao][n_ao] */
    const double *dm1_spin_ao,   /* [n_ao][n_ao], nullable when restricted */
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
    const char *raw_wfx_text,    /* nullable */
    int64_t raw_wfx_len,
    int32_t is_ks,               /* Kohn-Sham orbitals: no pair density; xc_functional is then required */
    const char *xc_functional,   /* nullable unless is_ks */
    int32_t n_terms,             /* energy-term manifest of the exported SCF energy; 0 for none */
    const char *term_state,
    const char *term_identity,
    const char *term_names,      /* [n_terms] fields of 32 bytes */
    const double *term_values,   /* [n_terms], hartree */
    int32_t n_approx,            /* declared two-electron approximations; 0 for an exact treatment */
    const char *approx_component, /* [n_approx] fields of 16 bytes */
    const char *approx_method,    /* [n_approx] fields of 32 bytes */
    const char *approx_aux,       /* [n_approx] fields of 192 bytes */
    const int32_t *approx_robust) /* [n_approx], 0 or 1 */
{
    if (!path || !path[0] || n_atoms <= 0 || n_ao <= 0 || n_prims <= 0 || n_mo <= 0 ||
        !atomic_z_f64 || !nuclear_charges || !atom_xyz || !atom_names_fixed ||
        !prim_centers_1based || !prim_types || !prim_lxyz || !prim_exps ||
        !mo_occ || !mo_energy || !mo_spin || !mo_prim || !s_ao || !dm1_ao) {
        return -1;
    }
    if (n_basis_shell_records < 0 || n_basis_shell_primitives < 0 ||
        ((n_basis_shell_records == 0) != (n_basis_shell_primitives == 0)) ||
        (n_basis_shell_records > 0 &&
         (!basis_shell_centers_1based || !basis_shell_l || !basis_shell_cart || !basis_shell_group ||
          !basis_shell_coeffs_normalized || !basis_shell_prim_off || !basis_shell_exps || !basis_shell_coeffs))) {
        return -1;
    }

    if ((is_ks != 0 && is_ks != 1) || (is_ks && (!xc_functional || !xc_functional[0])) ||
        n_terms < 0 || n_terms > 32 || (n_terms > 0 && (!term_names || !term_values || !term_state || !term_identity)) ||
        n_approx < 0 || n_approx > 64 ||
        (n_approx > 0 && (!approx_component || !approx_method || !approx_aux || !approx_robust))) {
        return -1;
    }
    for (int32_t i = 0; i < n_terms; ++i) {
        if (!isfinite(term_values[i]) || term_names[(size_t)i * 32u] == '\0' ||
            memchr(term_names + (size_t)i * 32u, '\0', 32u) == NULL) {
            return -1;
        }
    }

    int32_t *ctr0 = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *lx = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *ly = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *lz = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *shell_ctr0 = n_basis_shell_records > 0
        ? (int32_t *)calloc((size_t)n_basis_shell_records, sizeof(int32_t)) : NULL;
    char *spin_strs = (char *)calloc((size_t)n_mo * 16u, 1u);
    double *t_prim_ao_row = t_prim_ao_colmajor
        ? (double *)calloc((size_t)n_prims * (size_t)n_ao, sizeof(double))
        : NULL;

    if (!ctr0 || !lx || !ly || !lz || !spin_strs || (n_basis_shell_records > 0 && !shell_ctr0) ||
        (t_prim_ao_colmajor && !t_prim_ao_row)) {
        free(ctr0); free(lx); free(ly); free(lz); free(shell_ctr0); free(spin_strs); free(t_prim_ao_row);
        return -2;
    }

    for (int32_t i = 0; i < n_prims; ++i) {
        ctr0[i] = prim_centers_1based[i] - 1;
        lx[i] = prim_lxyz[3 * i + 0];
        ly[i] = prim_lxyz[3 * i + 1];
        lz[i] = prim_lxyz[3 * i + 2];
    }
    for (int32_t i = 0; i < n_basis_shell_records; ++i) {
        int32_t p0 = basis_shell_prim_off[i];
        int32_t p1 = basis_shell_prim_off[i + 1];
        if (basis_shell_centers_1based[i] < 1 || basis_shell_centers_1based[i] > n_atoms ||
            basis_shell_l[i] < 0 || basis_shell_l[i] > 8 ||
            (basis_shell_cart[i] != 0 && basis_shell_cart[i] != 1) || basis_shell_group[i] < 0 ||
            (basis_shell_coeffs_normalized[i] != 0 && basis_shell_coeffs_normalized[i] != 1) ||
            p0 < 0 || p1 <= p0 || p1 > n_basis_shell_primitives) {
            free(ctr0); free(lx); free(ly); free(lz); free(shell_ctr0); free(spin_strs); free(t_prim_ao_row);
            return -1;
        }
        shell_ctr0[i] = basis_shell_centers_1based[i] - 1;
    }
    if (n_basis_shell_records > 0 &&
        (basis_shell_prim_off[0] != 0 || basis_shell_prim_off[n_basis_shell_records] != n_basis_shell_primitives)) {
        free(ctr0); free(lx); free(ly); free(lz); free(shell_ctr0); free(spin_strs); free(t_prim_ao_row);
        return -1;
    }
    for (int32_t i = 0; i < n_basis_shell_primitives; ++i) {
        if (!isfinite(basis_shell_exps[i]) || basis_shell_exps[i] <= 0.0 ||
            !isfinite(basis_shell_coeffs[i])) {
            free(ctr0); free(lx); free(ly); free(lz); free(shell_ctr0); free(spin_strs); free(t_prim_ao_row);
            return -1;
        }
    }
    for (int32_t m = 0; m < n_mo; ++m) {
        const char *lbl = (mo_spin[m] == 1) ? "Alpha" : ((mo_spin[m] == 2) ? "Beta" : "Alpha and Beta");
        strncpy(spin_strs + (size_t)m * 16u, lbl, 15u);
    }
    if (t_prim_ao_colmajor && t_prim_ao_row) {
        for (int32_t iao = 0; iao < n_ao; ++iao) {
            for (int32_t ip = 0; ip < n_prims; ++ip) {
                t_prim_ao_row[(size_t)ip * (size_t)n_ao + (size_t)iao] =
                    t_prim_ao_colmajor[(size_t)iao * (size_t)n_prims + (size_t)ip];
            }
        }
    }

    size_t plen = strlen(path);
    char *tmp_path = (char *)malloc(plen + 64u);
    if (!tmp_path) {
        free(ctr0); free(lx); free(ly); free(lz); free(shell_ctr0); free(spin_strs); free(t_prim_ao_row);
        return -2;
    }
    snprintf(tmp_path, plen + 64u, "%s.tmp.%ld", path, (long)getpid());

    aim_h5_lock();
    H5E_auto2_t old_efunc = NULL;
    void *old_edata = NULL;
    H5Eget_auto2(H5E_DEFAULT, &old_efunc, &old_edata);
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    int ok = 0;
    hid_t fid = -1;

    if (fapl >= 0 && fcpl >= 0) {
        H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110);
        H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
        fid = H5Fcreate(tmp_path, H5F_ACC_TRUNC, fcpl, fapl);
    }
    if (fapl >= 0) H5Pclose(fapl);
    if (fcpl >= 0) H5Pclose(fcpl);

    if (fid >= 0) {
        ok = put_str_attr(fid, "format", "aimh5") &&
             put_str_attr(fid, "format_name", "AIM HDF5") &&
             put_str_attr(fid, "format_version", "1.0.0") &&
             put_str_attr(fid, "container_kind", "single_molecule") &&
             put_str_attr(fid, "units", "hartree_atomic_units") &&
             put_i32_attr(fid, "index_base", 0) &&
             put_str_attr(fid, "producer", "LSDalton") &&
             put_str_attr(fid, "hdf5_libver", "v110");

        /* All 14 canonical aimh5 1.0.0 groups */
        hid_t g_geom   = ok ? make_group(fid, "geometry") : -1;
        hid_t g_sys    = ok ? make_group(fid, "system") : -1;
        hid_t g_bas    = ok ? make_group(fid, "basis") : -1;
        hid_t g_orb    = ok ? make_group(fid, "orbitals") : -1;
        hid_t g_rdm    = ok ? make_group(fid, "rdm") : -1;
        hid_t g_fld    = ok ? make_group(fid, "fields") : -1;
        hid_t g_mc     = ok ? make_group(fid, "multicomponent") : -1;
        hid_t g_int    = ok ? make_group(fid, "integrals") : -1;
        hid_t g_approx = ok ? make_group(fid, "approx_density") : -1;
        hid_t g_aim    = ok ? make_group(fid, "aim") : -1;
        hid_t g_meta   = ok ? make_group(fid, "metadata") : -1;
        hid_t g_traj   = ok ? make_group(fid, "trajectory") : -1;
        hid_t g_resp   = ok ? make_group(fid, "response") : -1;
        hid_t g_pass   = ok ? make_group(fid, "wfx_passthrough") : -1;

        ok = (g_geom >= 0 && g_sys >= 0 && g_bas >= 0 && g_orb >= 0 && g_rdm >= 0 &&
              g_fld >= 0 && g_mc >= 0 && g_int >= 0 && g_approx >= 0 && g_aim >= 0 &&
              g_meta >= 0 && g_traj >= 0 && g_resp >= 0 && g_pass >= 0);

        if (ok) {
            hsize_t d_nat[1] = {(hsize_t)n_atoms};
            hsize_t d_xyz[2] = {(hsize_t)n_atoms, 3u};
            ok = put_scalar(g_geom, "n_atoms", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_atoms) &&
                 put_array(g_geom, "atomic_numbers", 1, d_nat, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, atomic_z_f64) &&
                 put_array(g_geom, "nuclear_charges", 1, d_nat, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, nuclear_charges) &&
                 put_array(g_geom, "coordinates_bohr", 2, d_xyz, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, atom_xyz) &&
                 put_str_array(g_geom, "atom_names", (hsize_t)n_atoms, 8u, atom_names_fixed);
        }

        if (ok) {
            int32_t zero = 0, one = 1;
            double ne_f64 = (double)n_elec;
            double c_au = 137.035999084;
            ok = put_str_scalar(g_sys, "title", title ? title : "LSDalton AIM Export") &&
                 put_str_scalar(g_sys, "keywords", "GTO") &&
                 put_str_scalar(g_sys, "model", model ? model : "LSDalton") &&
                 put_scalar(g_sys, "net_charge", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &net_charge) &&
                 put_scalar(g_sys, "n_electrons", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &ne_f64) &&
                 put_scalar(g_sys, "energy_hartree", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &e_total) &&
                 put_scalar(g_sys, "nuclear_repulsion_hartree", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &e_nuc) &&
                 put_scalar(g_sys, "electronic_kinetic_energy_hartree", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &e_kin) &&
                 put_scalar(g_sys, "virial_ratio", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &virial) &&
                 put_scalar(g_sys, "is_four_component", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &zero) &&
                 put_scalar(g_sys, "is_spinor", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &zero) &&
                 put_scalar(g_sys, "is_spin_free", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &one) &&
                 put_scalar(g_sys, "c_au", H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, &c_au) &&
                 put_scalar(g_sys, "n_alpha_electrons", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_alpha) &&
                 put_scalar(g_sys, "n_beta_electrons", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_beta) &&
                 put_scalar(g_sys, "multiplicity", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &spin_mult) &&
                 put_scalar(g_sys, "n_perturbations", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &zero) &&
                 put_scalar(g_sys, "pair_density_unavailable", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &is_ks) &&
                 put_scalar(g_sys, "no_exchange", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &zero) &&
                 put_str_scalar(g_sys, "aim_extended_wfx_version", "3.0");
        }

        /* Kohn-Sham orbitals: the functional that the KS determinant belongs to (the flag is above). */
        if (ok && is_ks) {
            ok = put_str_scalar(g_sys, "xc_functional", xc_functional);
        }

        /* Native energy terms of the exported SCF energy: /system/native_energy_terms/{state,identity,names,
           values_hartree}, the layout the AIM reader takes from the WFX block of the same name. */
        if (ok && n_terms > 0) {
            hid_t g_nt = make_group(g_sys, "native_energy_terms");
            hsize_t d_nt[1] = {(hsize_t)n_terms};
            ok = g_nt >= 0 &&
                 put_str_scalar(g_nt, "state", term_state) &&
                 put_str_scalar(g_nt, "identity", term_identity) &&
                 put_str_array(g_nt, "names", (hsize_t)n_terms, 32u, term_names) &&
                 put_array(g_nt, "values_hartree", 1, d_nt, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, term_values);
            if (g_nt >= 0) H5Gclose(g_nt);
        }

        /* Declared approximations of the two-electron operator (group absent: the operator is exact). */
        if (ok && n_approx > 0) {
            hid_t g_ap = make_group(g_sys, "two_electron_approximation");
            hsize_t d_ap[1] = {(hsize_t)n_approx};
            ok = g_ap >= 0 &&
                 put_scalar(g_ap, "n_records", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_approx) &&
                 put_str_array(g_ap, "component", (hsize_t)n_approx, 16u, approx_component) &&
                 put_str_array(g_ap, "method", (hsize_t)n_approx, 32u, approx_method) &&
                 put_str_array(g_ap, "auxiliary_basis", (hsize_t)n_approx, 192u, approx_aux) &&
                 put_array(g_ap, "robust", 1, d_ap, H5T_NATIVE_INT32, H5T_NATIVE_INT32, approx_robust);
            if (g_ap >= 0) H5Gclose(g_ap);
        }

        if (ok) {
            hid_t g_es = make_group(g_bas, "electronic_scalar");
            hid_t g_up = (g_es >= 0) ? make_group(g_es, "unrolled_primitives") : -1;
            hsize_t d_np[1] = {(hsize_t)n_prims};
            hsize_t d_tpa[2] = {(hsize_t)n_prims, (hsize_t)n_ao};
            ok = (g_es >= 0 && g_up >= 0) &&
                 put_scalar(g_bas, "n_ao", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_ao) &&
                 put_scalar(g_bas, "n_primitives", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_prims) &&
                 put_scalar(g_up, "n_primitives", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_prims) &&
                 put_array(g_up, "center_index", 1, d_np, H5T_NATIVE_INT32, H5T_NATIVE_INT32, ctr0) &&
                 put_array(g_up, "keith_type", 1, d_np, H5T_NATIVE_INT32, H5T_NATIVE_INT32, prim_types) &&
                 put_array(g_up, "lx", 1, d_np, H5T_NATIVE_INT32, H5T_NATIVE_INT32, lx) &&
                 put_array(g_up, "ly", 1, d_np, H5T_NATIVE_INT32, H5T_NATIVE_INT32, ly) &&
                 put_array(g_up, "lz", 1, d_np, H5T_NATIVE_INT32, H5T_NATIVE_INT32, lz) &&
                 put_array(g_up, "exponents", 1, d_np, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, prim_exps);
            if (ok && t_prim_ao_row) {
                ok = put_array(g_up, "t_prim_ao", 2, d_tpa, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, t_prim_ao_row);
            }
            if (ok && n_basis_shell_records > 0) {
                hid_t g_shell = make_group(g_es, "contracted_shells");
                hsize_t d_shell[1] = {(hsize_t)n_basis_shell_records};
                hsize_t d_offsets[1] = {(hsize_t)n_basis_shell_records + 1u};
                hsize_t d_shell_prims[1] = {(hsize_t)n_basis_shell_primitives};
                ok = g_shell >= 0 &&
                     put_scalar(g_shell, "n_shell_records", H5T_NATIVE_INT32, H5T_NATIVE_INT32,
                                &n_basis_shell_records) &&
                     put_scalar(g_shell, "n_primitives", H5T_NATIVE_INT32, H5T_NATIVE_INT32,
                                &n_basis_shell_primitives) &&
                     put_array(g_shell, "center_index", 1, d_shell, H5T_NATIVE_INT32, H5T_NATIVE_INT32,
                               shell_ctr0) &&
                     put_array(g_shell, "angular_momentum", 1, d_shell, H5T_NATIVE_INT32, H5T_NATIVE_INT32,
                               basis_shell_l) &&
                     put_array(g_shell, "is_cartesian", 1, d_shell, H5T_NATIVE_INT32, H5T_NATIVE_INT32,
                               basis_shell_cart) &&
                     put_array(g_shell, "group_index", 1, d_shell, H5T_NATIVE_INT32, H5T_NATIVE_INT32,
                               basis_shell_group) &&
                     put_array(g_shell, "coefficients_are_normalized", 1, d_shell, H5T_NATIVE_INT32,
                               H5T_NATIVE_INT32, basis_shell_coeffs_normalized) &&
                     put_array(g_shell, "primitive_offsets", 1, d_offsets, H5T_NATIVE_INT32,
                               H5T_NATIVE_INT32, basis_shell_prim_off) &&
                     put_array(g_shell, "exponents", 1, d_shell_prims, H5T_NATIVE_DOUBLE,
                               H5T_NATIVE_DOUBLE, basis_shell_exps) &&
                     put_array(g_shell, "contraction_coefficients", 1, d_shell_prims, H5T_NATIVE_DOUBLE,
                               H5T_NATIVE_DOUBLE, basis_shell_coeffs);
                if (g_shell >= 0) H5Gclose(g_shell);
            }
            if (g_up >= 0) H5Gclose(g_up);
            if (g_es >= 0) H5Gclose(g_es);
        }

        if (ok) {
            hsize_t d_nmo[1] = {(hsize_t)n_mo};
            hsize_t d_mc[2] = {(hsize_t)n_mo, (hsize_t)n_prims};
            ok = put_scalar(g_orb, "mo_count", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &n_mo) &&
                 put_array(g_orb, "occupations", 1, d_nmo, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, mo_occ) &&
                 put_array(g_orb, "energies_hartree", 1, d_nmo, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, mo_energy) &&
                 put_array(g_orb, "prim_coeffs_re", 2, d_mc, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, mo_prim) &&
                 put_str_array(g_orb, "spin_types", (hsize_t)n_mo, 16u, spin_strs);
        }

        if (ok) {
            hsize_t d_ao[2] = {(hsize_t)n_ao, (hsize_t)n_ao};
            ok = put_array(g_rdm, "dm1_ao", 2, d_ao, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, dm1_ao);
            if (ok && is_unrestricted && dm1_spin_ao) {
                ok = put_array(g_rdm, "dm1_spin_ao", 2, d_ao, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, dm1_spin_ao);
            }
        }

        if (ok) {
            int32_t has_int = 1;
            hsize_t d_ao[2] = {(hsize_t)n_ao, (hsize_t)n_ao};
            ok = put_scalar(g_int, "has_integrals", H5T_NATIVE_INT32, H5T_NATIVE_INT32, &has_int) &&
                 put_array(g_int, "overlap", 2, d_ao, H5T_NATIVE_DOUBLE, H5T_NATIVE_DOUBLE, s_ao);
        }

        if (ok) {
            ok = put_str_scalar(g_meta, "producer", "LSDalton") &&
                 put_str_scalar(g_meta, "format_version", "1.0.0") &&
                 put_str_scalar(g_meta, "wfx_source_tag", "3.0");
        }

        if (ok && raw_wfx_text && raw_wfx_len > 0) {
            hsize_t d_raw[1] = {(hsize_t)raw_wfx_len};
            ok = put_array(g_pass, "raw_wfx_text", 1, d_raw, H5T_NATIVE_UINT8, H5T_NATIVE_UINT8,
                           (const uint8_t *)raw_wfx_text);
        }

        if (g_pass >= 0) H5Gclose(g_pass);
        if (g_resp >= 0) H5Gclose(g_resp);
        if (g_traj >= 0) H5Gclose(g_traj);
        if (g_meta >= 0) H5Gclose(g_meta);
        if (g_aim >= 0) H5Gclose(g_aim);
        if (g_approx >= 0) H5Gclose(g_approx);
        if (g_int >= 0) H5Gclose(g_int);
        if (g_mc >= 0) H5Gclose(g_mc);
        if (g_fld >= 0) H5Gclose(g_fld);
        if (g_rdm >= 0) H5Gclose(g_rdm);
        if (g_orb >= 0) H5Gclose(g_orb);
        if (g_bas >= 0) H5Gclose(g_bas);
        if (g_sys >= 0) H5Gclose(g_sys);
        if (g_geom >= 0) H5Gclose(g_geom);
        H5Fclose(fid);
    }

    H5Eset_auto2(H5E_DEFAULT, old_efunc, old_edata);
    aim_h5_unlock();

    if (!ok || rename(tmp_path, path) != 0) {
        (void)remove(tmp_path);
        ok = 0;
    }

    free(tmp_path);
    free(ctr0);
    free(lx);
    free(ly);
    free(lz);
    free(shell_ctr0);
    free(spin_strs);
    free(t_prim_ao_row);
    return ok ? 0 : -3;
}
