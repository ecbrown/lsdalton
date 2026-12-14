#!/usr/bin/env python3
"""Standalone converter from LSDalton AIM-WFX-3.0 (.wfx) to canonical 14-group aimh5 1.0.0 (.aimh5)."""

import argparse
import os
import re
import sys

import h5py
import numpy as np

CANONICAL_GROUPS = (
    "geometry",
    "system",
    "basis",
    "orbitals",
    "rdm",
    "fields",
    "multicomponent",
    "integrals",
    "approx_density",
    "aim",
    "metadata",
    "trajectory",
    "response",
    "wfx_passthrough",
)

KEITH_TAB35 = (
    (0, 0, 0),
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1),
    (3, 0, 0), (0, 3, 0), (0, 0, 3),
    (2, 1, 0), (2, 0, 1), (0, 2, 1), (1, 2, 0), (1, 0, 2), (0, 1, 2), (1, 1, 1),
    (4, 0, 0), (0, 4, 0), (0, 0, 4),
    (3, 1, 0), (3, 0, 1), (1, 3, 0), (0, 3, 1), (1, 0, 3), (0, 1, 3),
    (2, 2, 0), (2, 0, 2), (0, 2, 2),
    (2, 1, 1), (1, 2, 1), (1, 1, 2),
)


def keith_to_lxyz(ptype: int) -> tuple[int, int, int]:
    if 1 <= ptype <= 35:
        return KEITH_TAB35[ptype - 1]
    if 36 <= ptype <= 56:
        rem = ptype - 36
        for lx in range(6):
            row = 6 - lx
            if rem < row:
                return (lx, rem, 5 - lx - rem)
            rem -= row
    if 57 <= ptype <= 84:
        rem = ptype - 57
        for lx in range(7):
            row = 7 - lx
            if rem < row:
                return (lx, rem, 6 - lx - rem)
            rem -= row
    raise ValueError(f"Unsupported Keith primitive type: {ptype}")


def extract_tag(text: str, tag: str, default: str = "") -> str:
    m = re.search(rf"<{re.escape(tag)}>\s*(.*?)\s*</{re.escape(tag)}>", text, re.S)
    return m.group(1).strip() if m else default


def extract_floats(text: str, tag: str) -> list[float]:
    raw = extract_tag(text, tag)
    if not raw:
        return []
    return [float(tok.replace("D", "E").replace("d", "e")) for tok in raw.split()]


def extract_ints(text: str, tag: str) -> list[int]:
    raw = extract_tag(text, tag)
    if not raw:
        return []
    return [int(tok) for tok in raw.split()]


def convert_wfx_to_aimh5(wfx_path: str, out_path: str) -> None:
    with open(wfx_path, "r", encoding="utf-8") as fh:
        raw_text = fh.read()

    title = extract_tag(raw_text, "Title", "LSDalton AIM Export")
    keywords = extract_tag(raw_text, "Keywords", "GTO")
    model = extract_tag(raw_text, "Model", "LSDalton")
    n_atoms = extract_ints(raw_text, "Number of Nuclei")[0]
    n_mo = extract_ints(raw_text, "Number of Occupied Molecular Orbitals")[0]
    n_prims = extract_ints(raw_text, "Number of Primitives")[0]
    net_charge = extract_floats(raw_text, "Net Charge")[0]
    n_elec = extract_floats(raw_text, "Number of Electrons")[0]
    n_alpha = extract_ints(raw_text, "Number of Alpha Electrons")[0]
    n_beta = extract_ints(raw_text, "Number of Beta Electrons")[0]
    spin_mult = extract_ints(raw_text, "Electronic Spin Multiplicity")[0]
    etot = extract_floats(raw_text, "Energy = T + Vne + Vee + Vnn")[0]
    virial = extract_floats(raw_text, "Virial Ratio (-V/T)")[0]

    names = extract_tag(raw_text, "Nuclear Names").splitlines()
    at_num = np.array(extract_floats(raw_text, "Atomic Numbers"), dtype=np.float64)
    nuc_q = np.array(extract_floats(raw_text, "Nuclear Charges"), dtype=np.float64)
    xyz = np.array(extract_floats(raw_text, "Nuclear Cartesian Coordinates"), dtype=np.float64).reshape(n_atoms, 3)

    p_ctr0 = np.array(extract_ints(raw_text, "Primitive Centers"), dtype=np.int32) - 1
    p_typ = np.array(extract_ints(raw_text, "Primitive Types"), dtype=np.int32)
    p_exp = np.array(extract_floats(raw_text, "Primitive Exponents"), dtype=np.float64)

    explicit_lxyz = extract_ints(raw_text, "Primitive Exponents Lx Ly Lz")
    if len(explicit_lxyz) == 3 * n_prims:
        lxyz = np.array(explicit_lxyz, dtype=np.int32).reshape(n_prims, 3)
    else:
        lxyz = np.array([keith_to_lxyz(int(t)) for t in p_typ], dtype=np.int32)

    occ = np.array(extract_floats(raw_text, "Molecular Orbital Occupation Numbers"), dtype=np.float64)
    ene = np.array(extract_floats(raw_text, "Molecular Orbital Energies"), dtype=np.float64)
    spins = [line.strip() for line in extract_tag(raw_text, "Molecular Orbital Spin Types").splitlines() if line.strip()]

    mo_sec = extract_tag(raw_text, "Molecular Orbital Primitive Coefficients")
    mo_blocks = re.split(r"<MO Number>\s*\d+\s*</MO Number>", mo_sec)
    coefs = np.zeros((n_mo, n_prims), dtype=np.float64)
    filled = 0
    for blk in mo_blocks:
        toks = [float(t.replace("D", "E").replace("d", "e")) for t in blk.split()]
        if toks:
            coefs[filled, :] = np.array(toks[:n_prims], dtype=np.float64)
            filled += 1
    if filled != n_mo:
        raise ValueError(f"Expected {n_mo} MO coefficient blocks in {wfx_path}, found {filled}")

    tmp_path = f"{out_path}.tmp.{os.getpid()}"
    try:
        with h5py.File(tmp_path, "w", libver=("v110", "v110")) as h5f:
            h5f.attrs["format"] = "aimh5"
            h5f.attrs["format_name"] = "AIM HDF5"
            h5f.attrs["format_version"] = "1.0.0"
            h5f.attrs["container_kind"] = "single_molecule"
            h5f.attrs["units"] = "hartree_atomic_units"
            h5f.attrs["index_base"] = np.int32(0)
            h5f.attrs["producer"] = "LSDalton"
            h5f.attrs["hdf5_libver"] = "v110"

            for grp_name in CANONICAL_GROUPS:
                h5f.create_group(grp_name)

            g_geom = h5f["geometry"]
            g_geom.create_dataset("n_atoms", data=np.int32(n_atoms))
            g_geom.create_dataset("atomic_numbers", data=at_num)
            g_geom.create_dataset("nuclear_charges", data=nuc_q)
            g_geom.create_dataset("coordinates_bohr", data=xyz)
            g_geom.create_dataset("atom_names", data=np.array([n.strip().encode("utf-8") for n in names], dtype="S8"))

            g_sys = h5f["system"]
            g_sys.create_dataset("title", data=np.bytes_(title.encode("utf-8")))
            g_sys.create_dataset("keywords", data=np.bytes_(keywords.encode("utf-8")))
            g_sys.create_dataset("model", data=np.bytes_(model.encode("utf-8")))
            g_sys.create_dataset("net_charge", data=np.float64(net_charge))
            g_sys.create_dataset("n_electrons", data=np.float64(n_elec))
            g_sys.create_dataset("energy_hartree", data=np.float64(etot))
            g_sys.create_dataset("virial_ratio", data=np.float64(virial))
            g_sys.create_dataset("is_four_component", data=np.int32(0))
            g_sys.create_dataset("is_spinor", data=np.int32(0))
            g_sys.create_dataset("is_spin_free", data=np.int32(1))
            g_sys.create_dataset("c_au", data=np.float64(137.035999084))
            g_sys.create_dataset("n_alpha_electrons", data=np.int32(n_alpha))
            g_sys.create_dataset("n_beta_electrons", data=np.int32(n_beta))
            g_sys.create_dataset("multiplicity", data=np.int32(spin_mult))
            g_sys.create_dataset("n_perturbations", data=np.int32(0))
            g_sys.create_dataset("pair_density_unavailable", data=np.int32(0))
            g_sys.create_dataset("no_exchange", data=np.int32(0))
            g_sys.create_dataset("aim_extended_wfx_version", data=np.bytes_(b"3.0"))

            g_bas = h5f["basis"]
            g_bas.create_dataset("n_primitives", data=np.int32(n_prims))
            g_up = g_bas.create_group("electronic_scalar").create_group("unrolled_primitives")
            g_up.create_dataset("n_primitives", data=np.int32(n_prims))
            g_up.create_dataset("center_index", data=p_ctr0)
            g_up.create_dataset("keith_type", data=p_typ)
            g_up.create_dataset("lx", data=lxyz[:, 0])
            g_up.create_dataset("ly", data=lxyz[:, 1])
            g_up.create_dataset("lz", data=lxyz[:, 2])
            g_up.create_dataset("exponents", data=p_exp)

            g_orb = h5f["orbitals"]
            g_orb.create_dataset("mo_count", data=np.int32(n_mo))
            g_orb.create_dataset("occupations", data=occ)
            g_orb.create_dataset("energies_hartree", data=ene)
            g_orb.create_dataset("prim_coeffs_re", data=coefs)
            g_orb.create_dataset("spin_types", data=np.array([s.encode("utf-8") for s in spins], dtype="S16"))

            h5f["integrals"].create_dataset("has_integrals", data=np.int32(0))
            g_meta = h5f["metadata"]
            g_meta.create_dataset("producer", data=np.bytes_(b"LSDalton"))
            g_meta.create_dataset("format_version", data=np.bytes_(b"1.0.0"))
            g_meta.create_dataset("wfx_source_tag", data=np.bytes_(b"3.0"))
            h5f["wfx_passthrough"].create_dataset("raw_wfx_text", data=np.frombuffer(raw_text.encode("utf-8"), dtype=np.uint8))

        os.replace(tmp_path, out_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def main() -> int:
    parser = argparse.ArgumentParser(description="Convert LSDalton .wfx to canonical 14-group aimh5 1.0.0")
    parser.add_argument("wfx", help="Input .wfx file path")
    parser.add_argument("-o", "--output", help="Output .aimh5/.h5 path (defaults to replacing .wfx with .aimh5)")
    args = parser.parse_args()
    out = args.output or (os.path.splitext(args.wfx)[0] + ".aimh5")
    convert_wfx_to_aimh5(args.wfx, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
