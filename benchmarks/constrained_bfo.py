# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Constrained search vs enumerate-then-filter, on the BiFeO3 example (4x2x2 B-site cell).

1. mat-sat-cas with every constraint inside the search (the example as shipped).
2. Enumerate, then filter, with every advantage given to the second route:
   * compositions are pre-screened with the composition-only constraints (charge neutrality,
     tolerance-factor window, magnetic fraction, mean spin), which costs nothing;
   * every symmetry-distinct arrangement of each surviving composition is enumerated (by
     mat-sat-cas used as a plain enumerator, and timed separately with enumlib);
   * each arrangement is filtered by the Zr-Zr rule and the native C++ stiffness code.
   Its accepted set must equal route 1's exactly: an independent check of all of route 1's
   pruning (gates, learned oracle clauses, partial-assignment pruning).

    python benchmarks/constrained_bfo.py [--enum /path/to/enum.x]
"""
from __future__ import annotations

import argparse
import itertools
import math
import pathlib
import subprocess
import tempfile
import time
from fractions import Fraction

import numpy as np
from pymatgen.core import Lattice, Structure

import mat_sat_cas as msc
from mat_sat_cas.examples import bfo_spiral_wave as bfo

SPECIES = [("Fe3+", 3, 0.645, 2.5, True), ("Ni2+", 2, 0.690, 1.0, True),
           ("Ti4+", 4, 0.605, 0.0, False), ("Zr4+", 4, 0.720, 0.0, False)]
STRAIN = [("Bulk_0pct", 0.30, 0.000), ("Comp_0_5pct", 0.55, 0.004), ("Tens_0_5pct", 0.40, 0.002)]
CELL = (4, 2, 2)
N = 16


def composition_ok(counts, tol_shift):
    """The example's gates 1-3 and charge neutrality, which depend only on the composition."""
    if sum(c * sp[1] for c, sp in zip(counts, SPECIES)) != 3 * N:
        return False
    if Fraction(sum(c for c, sp in zip(counts, SPECIES) if sp[4]), N) < Fraction(5, 8):
        return False
    if sum(Fraction(sp[3]).limit_denominator() * c for c, sp in zip(counts, SPECIES)) < N:
        return False
    mean_r = sum(c * sp[2] for c, sp in zip(counts, SPECIES)) / N
    t = (1.17 + 1.40) / (math.sqrt(2) * (mean_r + 1.40))
    return 0.878 - tol_shift - t <= 0 and t - 1.0 <= 0


def b_cell():
    return Structure(Lattice.rhombohedral(a=3.96, alpha=89.4), ["Fe"], [[0.5, 0.5, 0.5]]) * CELL


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--enum")
    args = ap.parse_args()

    # The couplings used for the numbers in benchmarks/README.md (the example's placeholders on
    # 2026-11-27). The example now uses estimates that let ~17x more crystals through
    bfo.PAIR_WEIGHT = np.array([[5.30, 2.20, 0, 0], [2.20, 1.50, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]) \
        * np.outer(bfo.SPINS, bfo.SPINS)

    # Route 1
    t0 = time.perf_counter()
    sols, engine, _ = bfo.run(max_solutions=10**9, verbose=False)
    t_ours = time.perf_counter() - t0
    ours = {tuple(s.species_per_site) for s in sols}
    print(f"route 1, constrained search: {len(ours)} crystals in {t_ours:.1f} s")

    # Shared pieces for route 2
    topo = engine.topology
    cell = b_cell()
    bond_i, bond_j, bond_delta = bfo.extract_periodic_bonds(cell, cutoff_A=4.1)
    bonds = [(int(i), int(j), *map(float, d)) for i, j, d in zip(bond_i, bond_j, bond_delta)]
    stiffness = msc.InorganicSatCasEngine(topo).add_helicity_stiffness_oracle(
        "B", np.asarray(bfo.PAIR_WEIGHT).tolist(), bonds, "Strain", "min_rho_rel")
    comps = [c for c in itertools.product(range(N + 1), repeat=4) if sum(c) == N
             and any(composition_ok(c, s[2]) for s in STRAIN)]
    knobs_for = {c: [k for k, s in enumerate(STRAIN) if composition_ok(c, s[2])] for c in comps}
    print(f"compositions passing the composition-only constraints: {len(comps)}")

    # Route 2a: enumerate every arrangement (mat-sat-cas as a plain enumerator), then filter
    b_topo = msc.topology_from_pymatgen(cell, sublattice_species={"B": [msc.SpeciesDef(s[0], s[1], {}) for s in SPECIES]},
                                        site_sublattice_labels=["B"] * N, neighbor_cutoff_A=0.5)
    t_enum = t_filter = 0.0
    n_orbits = 0
    per_comp = {}
    accepted = set()
    for c in comps:
        t1 = time.perf_counter()
        eng = msc.InorganicSatCasEngine(b_topo)
        for k, sp in enumerate(SPECIES[1:], start=1):
            sym = msc.sanitize_chem_token(sp[0])
            eng.add_symbolic_interval_gate(f"max{k}", f"count_B_{sym} - {c[k]}")
            eng.add_symbolic_interval_gate(f"min{k}", f"{c[k]} - count_B_{sym}")
        eng.enable_space_group_symmetry_breaking(1e-3)
        orbits = [list(s.species_per_site) for s in eng.solve(max_solutions=10**9)]
        t2 = time.perf_counter()
        for o in orbits:
            if any(o[i] == 3 and o[j] == 3 for i, j in zip(bond_i, bond_j)):
                continue  # Zr-Zr nearest neighbours
            rel = min(stiffness.relative_stiffness(o + [0]))
            for k in knobs_for[c]:
                if rel > 1e-9 and rel >= STRAIN[k][1]:
                    accepted.add(tuple(o) + (k,))
        t3 = time.perf_counter()
        t_enum += t2 - t1
        t_filter += t3 - t2
        n_orbits += len(orbits)
        per_comp[c] = len(orbits)
    print(f"route 2, enumerate then filter: {n_orbits} arrangements enumerated in {t_enum:.1f} s, "
          f"filtered in {t_filter:.1f} s -> {len(accepted)} crystals "
          f"({'same set as route 1' if accepted == ours else 'DIFFERENT from route 1'})")

    # Route 2b: enumlib's time to enumerate the same compositions (a lower bound on an
    # enumlib-based pipeline, which would also have to convert and filter every arrangement)
    if args.enum:
        lat = cell.lattice.matrix / np.array(CELL)[:, None]  # Primitive rhombohedral vectors
        t_enumlib = 0.0
        mismatches = 0
        for c in comps:
            lines = ["bfo", "bulk"] + [" ".join(f"{v:.10f}" for v in row) for row in lat]
            lines += [" 4 -nary case", "    1", " 0.0 0.0 0.0   0/1/2/3", f"    {N} {N}", "0.10000000E-06",
                      "full list of labelings", "# Concentration restrictions"]
            lines += [f"{k} {k} {N}" for k in c]
            sup = np.diag(CELL) @ lat
            fixed = ["<str>", "# 4x2x2"] + [" ".join(f"{v:.10f}" for v in row) for row in sup]
            with tempfile.TemporaryDirectory() as d:
                p = pathlib.Path(d)
                (p / "struct_enum.in").write_text("\n".join(lines) + "\n")
                (p / "fixed_cells.in").write_text("\n".join(fixed) + "\n")
                t1 = time.perf_counter()
                subprocess.run([args.enum], cwd=d, capture_output=True, text=True, check=True)
                t_enumlib += time.perf_counter() - t1
                text = (p / "struct_enum.out").read_text().splitlines()
                start = max(i for i, l in enumerate(text) if l.lstrip().startswith("start"))
                count = sum(1 for l in text[start + 1:] if l.strip())
                mismatches += count != per_comp[c]
        print(f"route 2 with enumlib: enumeration alone {t_enumlib:.1f} s "
              f"({'same arrangement counts' if mismatches == 0 else f'{mismatches} compositions with different counts'}); "
              f"plus filtering (>= {t_filter:.1f} s above, before any file conversion)")


if __name__ == "__main__":
    main()
