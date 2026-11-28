# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Builds the cells for the Fe-Ni / Ni-Ni exchange calculations (see docs/dft_protocol.md).

    python dft/make_cells.py [--out dft/cells]

Writes, per cell: <name>.cif, <name>.vasp (POSCAR), <name>_geometry.fdf (SIESTA lattice, coordinates and
initial spins) and manifest.json (every magnetic site's species, intended spin, pseudocubic
grid position, and the nearest-neighbour bonds between magnetic sites, with how many periodic
bonds join each pair). Every cell is checked before anything is written:
  * charge balance (Bi3+, Fe3+, Ni2+, Ti4+, O2-)
  * the nearest-neighbour graph of B sites: 6 bonds per site, bipartite, matching the intended
    antiferromagnetic order (G-type for BiFeO3, AF2 for NiO)

Cells:
  nio_af2         NiO, rhombohedral AF2 cell (2 Ni, 2 O): calibration of U(Ni) against the
                  measured 180 deg Ni-O-Ni coupling
  bfo_prim        BiFeO3 R3c primitive cell (2 f.u., 10 atoms), G-type: calibration of U(Fe)
  bfo_prim_fm     the same, ferromagnetic: total-energy cross-check of the sign and scale
  bfo_pc_undoped  BiFeO3 pseudocubic 2x2x2 (8 f.u., 40 atoms), G-type: reference for the doped cells
  bfo_pc_feni     Bi8Fe6NiTiO24: Ni with Fe neighbours only; Ti on the far (body-diagonal) site
  bfo_pc_nini     Bi8Fe4Ni2Ti2O24: a nearest-neighbour Ni-Ni pair, Ti on the far site of each Ni
  bfo_pc_feni_tinn  Bi8Fe6NiTiO24 with Ti next to Ni: sensitivity of J(Fe-Ni) to the local environment
"""
from __future__ import annotations

import argparse
import itertools
import json
import pathlib

import numpy as np
from pymatgen.core import Lattice, Structure

# R3c BiFeO3, Kubel & Schmid, Acta Cryst. B46, 698 (1990), hexagonal setting (docs/physics_dossier.yaml)
A_HEX, C_HEX = 5.57874, 13.8688
WYCKOFF = {"Bi": (0, 0, 0), "Fe": (0, 0, 0.22077), "O": (0.4428, 0.0187, 0.9520)}
NIO_A = 4.1771  # Rocksalt NiO at room temperature
CHARGE = {"Bi": 3, "Fe": 3, "Ni": 2, "Ti": 4, "O": -2}
INIT_MOMENT = {"Fe": 4.0, "Ni": 1.7}  # mu_B, starting values only
# B-B bonds of interest: BiFeO3 nearest neighbours (~3.9-4.0 A, Fe-O-Fe ~154 deg); NiO 180 deg
# Ni-O-Ni pairs (4.18 A; the 90 deg pairs at 2.95 A are excluded)
NN_WINDOW = {"bfo": (3.5, 4.3), "nio": (4.0, 4.3)}


def r3c_hex():
    return Structure.from_spacegroup("R3c", Lattice.hexagonal(A_HEX, C_HEX), list(WYCKOFF), list(WYCKOFF.values()))


def resample(hex_struct, new_lattice_hexfrac, n_expected):
    """Every atom of the hexagonal cell, plus rhombohedral-lattice translations, folded into a cell
    whose lattice vectors are given in hexagonal fractional coordinates (rows)."""
    p = np.array([[2 / 3, 1 / 3, 1 / 3], [-1 / 3, 1 / 3, 1 / 3], [-1 / 3, -2 / 3, 1 / 3]])
    m = np.asarray(new_lattice_hexfrac, dtype=float)
    to_new = np.linalg.inv(m.T)
    species, coords = [], []
    for site in hex_struct:
        for t in itertools.product(range(-2, 3), repeat=3):
            f = to_new @ (site.frac_coords + np.array(t) @ p)
            f = f - np.floor(f + 1e-9)
            if any(np.allclose((f - g + 0.5) % 1 - 0.5, 0, atol=1e-6) for g, s in zip(coords, species) if s == site.specie.symbol):
                continue
            species.append(site.specie.symbol)
            coords.append(f)
    lattice = Lattice(m @ hex_struct.lattice.matrix)
    out = Structure(lattice, species, coords)
    assert len(out) == n_expected, f"expected {n_expected} atoms, got {len(out)}"
    return out


def bfo_primitive():
    # Rhombohedral primitive vectors (obverse setting): a_r = 5.634 A, alpha = 59.35 deg
    p = [[2 / 3, 1 / 3, 1 / 3], [-1 / 3, 1 / 3, 1 / 3], [-1 / 3, -2 / 3, 1 / 3]]
    return resample(r3c_hex(), p, 10)


def bfo_pseudocubic():
    # The R3c primitive cell is face-centred relative to the doubled pseudocubic cell, so the
    # 2x2x2 pseudocubic cell is -p_i + p_j + p_k (4 primitive cells, 40 atoms, ~7.9 A, ~89.4 deg)
    p = np.array([[2 / 3, 1 / 3, 1 / 3], [-1 / 3, 1 / 3, 1 / 3], [-1 / 3, -2 / 3, 1 / 3]])
    m = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]]) @ p
    s = resample(r3c_hex(), m, 40)
    lengths, angles = s.lattice.abc, s.lattice.angles
    assert all(7.8 < x < 8.1 for x in lengths) and all(88 < x < 92 for x in angles), (lengths, angles)
    return s


def nio_af2():
    # fcc primitive vectors a1, a2, a3; AF2 cell a2+a3, a1+a3, a1+a2. Ni at 0 (plane m = 0) and at a3
    # (m = 1): spins alternate between successive (111) planes x + y + z = m a
    a = NIO_A
    lat = Lattice(np.array([[1, 0.5, 0.5], [0.5, 1, 0.5], [0.5, 0.5, 1]]) * a)
    cart = {"Ni": [[0, 0, 0], [0.5 * a, 0.5 * a, 0]], "O": [[0.5 * a, 0, 0], [a, 0.5 * a, 0]]}
    species = [s for s in cart for _ in cart[s]]
    coords = [c for s in cart for c in cart[s]]
    return Structure(lat, species, coords, coords_are_cartesian=True)


def b_sites(s):
    return [i for i, site in enumerate(s) if site.specie.symbol in ("Fe", "Ni", "Ti")]


def nn_bonds(s, window):
    """B-site bonds with length in `window`, as (i, j, image of j, length), one entry per periodic
    bond: (i, j, R) and (j, i, -R) are the same bond."""
    idx = set(b_sites(s))
    seen, out = set(), []
    for i in sorted(idx):
        for nb in s.get_neighbors(s[i], window[1]):
            j, d = nb.index, float(nb.nn_distance)
            if j not in idx or d < window[0]:
                continue
            img = tuple(int(round(x)) for x in nb.image)
            key = (i, j, img) if (i, j, img) <= (j, i, tuple(-x for x in img)) else (j, i, tuple(-x for x in img))
            if key not in seen:
                seen.add(key)
                out.append((*key, d))
    return out


def two_colour(s, bonds):
    sites = b_sites(s)
    adj = {i: [] for i in sites}
    for i, j, _, _ in bonds:
        adj[i].append(j)
        adj[j].append(i)
    colour = {sites[0]: 1}
    stack = [sites[0]]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in colour:
                colour[v] = -colour[u]
                stack.append(v)
            elif colour[v] == colour[u]:
                raise AssertionError("nearest-neighbour graph is not bipartite")
    return colour


def check_and_describe(name, s, window, spin_of=None):
    q = sum(CHARGE[site.specie.symbol] for site in s)
    assert q == 0, f"{name}: net formal charge {q}"
    bonds = nn_bonds(s, window)
    per_site = {i: 0 for i in b_sites(s)}
    for i, j, _, _ in bonds:
        per_site[i] += 1
        per_site[j] += 1
    assert all(n == 6 for n in per_site.values()), f"{name}: B sites with != 6 neighbours: {per_site}"
    colour = two_colour(s, bonds)
    spins = {}
    for i in b_sites(s):
        sp = s[i].specie.symbol
        spins[i] = 0.0 if sp == "Ti" else INIT_MOMENT[sp] * (spin_of(i, colour) if spin_of else colour[i])
    pairs = {}
    for i, j, img, d in bonds:
        key = (i, j)
        pairs.setdefault(key, {"i": i, "j": j, "species": f"{s[i].specie.symbol}-{s[j].specie.symbol}",
                               "n_bonds": 0, "images": [], "distances_A": []})
        pairs[key]["n_bonds"] += 1
        pairs[key]["images"].append(list(img))
        pairs[key]["distances_A"].append(round(d, 4))
    return {
        "formula": s.composition.formula.replace(" ", ""),
        "n_atoms": len(s),
        "lattice_abc_A": [round(x, 5) for x in s.lattice.abc],
        "lattice_angles_deg": [round(x, 3) for x in s.lattice.angles],
        "magnetic_sites": [{"index": i, "species": s[i].specie.symbol, "initial_moment_muB": spins[i],
                            "sublattice": colour[i]} for i in b_sites(s)],
        "nn_pairs": list(pairs.values()),
    }, spins


def grid_positions(s):
    """Pseudocubic 2x2x2 grid coordinates of the B sites (first B site at the origin)."""
    sites = b_sites(s)
    f0 = s[sites[0]].frac_coords
    out = {}
    for i in sites:
        d = (s[i].frac_coords - f0 + 0.25) % 1.0 - 0.25
        g = tuple(int(round(2 * x)) % 2 for x in d)
        out[i] = g
    assert len(set(out.values())) == 8, "B sites do not form a 2x2x2 grid"
    return out


def substitute(s, choices):
    s = s.copy()
    for i, sp in choices.items():
        s.replace(i, sp)
    return s


def write(out_dir, name, s, spins, manifest):
    s.to(filename=str(out_dir / f"{name}.cif"))
    s.to(filename=str(out_dir / f"{name}.vasp"), fmt="poscar")  # For VASP or any POSCAR reader
    labels = sorted({site.specie.symbol for site in s}, key=lambda x: ["Bi", "Fe", "Ni", "Ti", "O"].index(x))
    z = {"Bi": 83, "Fe": 26, "Ni": 28, "Ti": 22, "O": 8}
    lines = [f"# {name}: {manifest['formula']} (generated by dft/make_cells.py)",
             f"NumberOfAtoms {len(s)}", f"NumberOfSpecies {len(labels)}",
             "%block ChemicalSpeciesLabel"]
    lines += [f"  {k + 1} {z[l]} {l}" for k, l in enumerate(labels)]
    lines += ["%endblock ChemicalSpeciesLabel", "LatticeConstant 1.0 Ang", "%block LatticeVectors"]
    lines += ["  " + " ".join(f"{v:14.8f}" for v in row) for row in s.lattice.matrix]
    lines += ["%endblock LatticeVectors", "AtomicCoordinatesFormat Ang", "%block AtomicCoordinatesAndAtomicSpecies"]
    lines += ["  " + " ".join(f"{v:14.8f}" for v in site.coords) + f"  {labels.index(site.specie.symbol) + 1}"
              f"  # {k + 1} {site.specie.symbol}" for k, site in enumerate(s)]
    lines += ["%endblock AtomicCoordinatesAndAtomicSpecies",
              "# Initial collinear moments (atom number in this file, value in mu_B)", "%block DM.InitSpin"]
    lines += [f"  {i + 1} {m:+.2f}" for i, m in sorted(spins.items()) if m != 0.0]
    lines += ["%endblock DM.InitSpin"]
    (out_dir / f"{name}_geometry.fdf").write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(pathlib.Path(__file__).resolve().parent / "cells"))
    args = ap.parse_args()
    out_dir = pathlib.Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = {}

    cells = {}
    nio = nio_af2()
    cells["nio_af2"] = (nio, "nio", None)
    prim = bfo_primitive()
    cells["bfo_prim"] = (prim, "bfo", None)
    cells["bfo_prim_fm"] = (prim, "bfo", lambda i, c: 1)

    pc = bfo_pseudocubic()
    grid = grid_positions(pc)
    at = {g: i for i, g in grid.items()}
    cells["bfo_pc_undoped"] = (pc, "bfo", None)
    cells["bfo_pc_feni"] = (substitute(pc, {at[(0, 0, 0)]: "Ni", at[(1, 1, 1)]: "Ti"}), "bfo", None)
    cells["bfo_pc_nini"] = (substitute(pc, {at[(0, 0, 0)]: "Ni", at[(1, 0, 0)]: "Ni",
                                            at[(1, 1, 1)]: "Ti", at[(0, 1, 1)]: "Ti"}), "bfo", None)
    cells["bfo_pc_feni_tinn"] = (substitute(pc, {at[(0, 0, 0)]: "Ni", at[(0, 0, 1)]: "Ti"}), "bfo", None)

    for name, (s, kind, spin_of) in cells.items():
        desc, spins = check_and_describe(name, s, NN_WINDOW[kind], spin_of)
        if kind == "bfo" and len(s) == 40:
            g = grid_positions(s)
            for m in desc["magnetic_sites"]:
                m["pseudocubic_grid"] = list(g[m["index"]])
        manifest[name] = desc
        write(out_dir, name, s, spins, desc)
        print(f"{name:18s} {desc['formula']:22s} {desc['n_atoms']:3d} atoms  "
              f"a,b,c = {desc['lattice_abc_A']}  angles = {desc['lattice_angles_deg']}  "
              f"NN pair types: {sorted({p['species'] for p in desc['nn_pairs']})}")
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1, default=int))  # numpy ints


if __name__ == "__main__":
    main()
