# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Count and time symmetry-distinct configurations with mat-sat-cas, enumlib and supercell.

All three tools are asked the same question: in one fixed supercell of a parent structure, with a
fixed number of each species on each sublattice, how many configurations are distinct under the
space group of the parent restricted to that supercell? (enumlib's fixed-cell mode, like the
other two, keeps configurations that repeat with a smaller period.)

    python benchmarks/compare_enumerators.py --enum /path/to/enum.x --supercell /path/to/supercell
                                             [--only NAME] [--timeout 1800] [--json out.json]

Tools that are not given are skipped. Needs pymatgen. Each tool runs in a fresh temporary
directory; wall-clock time includes reading input and symmetry analysis, not Python start-up.
supercell runs with "-n r1" so that it enumerates and merges everything but writes one CIF.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import math
import pathlib
import re
import subprocess
import sys
import tempfile
import time
from fractions import Fraction

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.io.cif import CifWriter

import mat_sat_cas as msc


@dataclasses.dataclass
class Sublattice:
    name: str
    frac: tuple                 # Representative position (fractional, parent cell)
    counts: dict                # Species -> number in the supercell, in a fixed order;
                                # "Vac" is a vacancy


@dataclasses.dataclass
class Case:
    name: str
    spacegroup: str
    lattice: Lattice
    sublattices: list
    cell: tuple                 # Supercell multiples of the parent cell


def perovskite(name, cell, a_counts, b_counts, o_counts):
    return Case(name, "Pm-3m", Lattice.cubic(3.905),
                [Sublattice("A", (0, 0, 0), a_counts),
                 Sublattice("B", (0.5, 0.5, 0.5), b_counts),
                 Sublattice("O", (0.5, 0.5, 0), o_counts)], cell)


def cases():
    out = []
    n = lambda c: c[0] * c[1] * c[2]
    for cell, counts in (((2, 2, 2), {"Fe": 4, "Ti": 4}),
                         ((3, 3, 3), {"Fe": 18, "Ti": 9}),
                         ((4, 4, 4), {"Fe": 60, "Ti": 4}),
                         ((4, 4, 4), {"Fe": 58, "Ti": 6}),
                         ((4, 4, 4), {"Fe": 60, "Ti": 2, "Mg": 2}),
                         ((4, 2, 2), {"Fe": 8, "Ti": 4, "Mg": 4})):
        label = "/".join(f"{s}{k}" for s, k in counts.items())
        out.append(perovskite(f"B {cell[0]}x{cell[1]}x{cell[2]} {label}", cell,
                              {"Sr": n(cell)}, counts, {"O": 3 * n(cell)}))
    out.append(perovskite("A+B 2x2x2 Sr4/La4 + Fe4/Ti4", (2, 2, 2),
                          {"Sr": 4, "La": 4}, {"Fe": 4, "Ti": 4}, {"O": 24}))
    out.append(perovskite("A+B+O 2x2x2 Sr4/La4 + Fe6/Ti2 + O22/Vac2", (2, 2, 2),
                          {"Sr": 4, "La": 4}, {"Fe": 6, "Ti": 2}, {"O": 22, "Vac": 2}))
    out.append(perovskite("A+B+O 2x2x2 Sr6/La2 + Fe4/Ti4 + O21/Vac3", (2, 2, 2),
                          {"Sr": 6, "La": 2}, {"Fe": 4, "Ti": 4}, {"O": 21, "Vac": 3}))
    # Non-orthogonal, polar, non-symmorphic: R3c BiFeO3 (Kubel & Schmid 1990), conventional
    # hexagonal cell (6 Fe), Fe/Ti on the Fe site, Bi and O fixed
    for cell, counts in (((2, 2, 1), {"Fe": 20, "Ti": 4}), ((2, 2, 1), {"Fe": 18, "Ti": 6})):
        k = math.prod(cell)
        label = "/".join(f"{s}{c}" for s, c in counts.items())
        out.append(Case(f"R3c BiFeO3 hex {cell[0]}x{cell[1]}x{cell[2]} {label}", "R3c", Lattice.hexagonal(5.57874, 13.8688),
                        [Sublattice("Bi", (0, 0, 0), {"Bi": 6 * k}),
                         Sublattice("Fe", (0, 0, 0.22077), counts),
                         Sublattice("O", (0.4428, 0.0187, 0.9520), {"O": 18 * k})], cell))
    return out


def parent_structure(case, placeholder=True):
    """Symmetric parent cell. placeholder=True: one dummy element per sublattice (for our
    topology); False: the real partial occupancies (for supercell's CIF)."""
    dummies = ["H", "He", "Li", "Be", "B", "C"]
    species, coords = [], []
    n_cells = math.prod(case.cell)
    for k, sl in enumerate(case.sublattices):
        if placeholder:
            species.append(dummies[k])
        else:
            mult = len(Structure.from_spacegroup(case.spacegroup, case.lattice, ["H"], [sl.frac]))
            total = n_cells * mult
            species.append({s: c / total for s, c in sl.counts.items() if s != "Vac"})
        coords.append(list(sl.frac))
    return Structure.from_spacegroup(case.spacegroup, case.lattice, species, coords)


# ---------------------------------------------------------------- mat-sat-cas
def run_ours(case, timeout):
    t0 = time.perf_counter()
    parent = parent_structure(case)
    sup = parent * case.cell
    dummies = {sp.symbol: k for k, sp in enumerate(parent.composition.elements)}
    order = {}
    for site in parent:
        order.setdefault(site.specie.symbol, len(order))
    labels = [case.sublattices[order[s.specie.symbol]].name for s in sup]
    species = {sl.name: [msc.SpeciesDef(sp, 0, {}) for sp in sl.counts] for sl in case.sublattices}
    topo = msc.topology_from_pymatgen(sup, sublattice_species=species, site_sublattice_labels=labels,
                                      neighbor_cutoff_A=0.5)
    eng = msc.InorganicSatCasEngine(topo)
    for sl in case.sublattices:
        for sp, c in list(sl.counts.items())[1:]:  # The first species takes the remainder
            eng.add_symbolic_interval_gate(f"n_{sl.name}_{sp}_max", f"count_{sl.name}_{sp} - {c}")
            eng.add_symbolic_interval_gate(f"n_{sl.name}_{sp}_min", f"{c} - count_{sl.name}_{sp}")
    eng.enable_space_group_symmetry_breaking(1e-3)
    eng.set_time_limit(timeout)
    count = len(eng.solve(max_solutions=10**9))
    elapsed = time.perf_counter() - t0
    if eng.last_solve_budget_exhausted:
        return {"count": None, "seconds": elapsed, "note": f"timed out after {count}"}
    return {"count": count, "seconds": elapsed, "group": eng.num_symmetries + 1}


# ---------------------------------------------------------------- enumlib
def enumlib_input(case):
    parent = parent_structure(case)
    names = []                       # Global label list
    for sl in case.sublattices:
        names += [(sl.name, sp) for sp in sl.counts]
    index = {lab: k for k, lab in enumerate(names)}
    order = {}
    for site in parent:
        order.setdefault(site.specie.symbol, len(order))
    lines = [case.name, "bulk"]
    lines += [" ".join(f"{v:.10f}" for v in row) for row in parent.lattice.matrix]
    lines.append(f" {len(names)} -nary case")
    lines.append(f"    {len(parent)} # Number of points in the multilattice")
    for site in parent:
        sl = case.sublattices[order[site.specie.symbol]]
        allowed = "/".join(str(index[(sl.name, sp)]) for sp in sl.counts)
        lines.append(" ".join(f"{v:.10f}" for v in site.coords) + f"   {allowed}")
    n = math.prod(case.cell)
    lines += [f"    {n} {n}", "0.10000000E-06", "full list of labelings", "# Concentration restrictions"]
    total = n * len(parent)
    for sl_name, sp in names:
        c = next(s for s in case.sublattices if s.name == sl_name).counts[sp]
        lines.append(f"{c} {c} {total}")
    # fixed_cells.in takes the supercell's lattice vectors in Cartesian coordinates
    sup_vectors = np.diag(case.cell) @ parent.lattice.matrix
    fixed = ["<str>", "# fixed cell"] + [" ".join(f"{v:.10f}" for v in row) for row in sup_vectors]
    return "\n".join(lines) + "\n", "\n".join(fixed) + "\n"


def run_enumlib(case, exe, timeout):
    struct_in, fixed = enumlib_input(case)
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d)
        (p / "struct_enum.in").write_text(struct_in)
        (p / "fixed_cells.in").write_text(fixed)
        t0 = time.perf_counter()
        try:
            proc = subprocess.run([exe], cwd=d, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return {"count": None, "seconds": timeout, "note": "timed out"}
        elapsed = time.perf_counter() - t0
        out = p / "struct_enum.out"
        if proc.returncode != 0 or not out.exists():
            text = proc.stdout + proc.stderr
            if "SIGSEGV" in text or "Bad Index" in text or proc.returncode < 0:
                # enum.x sizes its labelling table by the multinomial over all sites and labels; when
                # that overflows a 64-bit integer it crashes (or stops with "Bad Index Error")
                return {"count": None, "seconds": elapsed, "note": "crashed (labelling-table index overflow)"}
            return {"count": None, "seconds": elapsed, "note": text[-300:]}
        text = out.read_text().splitlines()
        start = max(i for i, l in enumerate(text) if l.lstrip().startswith("start"))
        count = sum(1 for l in text[start + 1:] if l.strip())
        return {"count": count, "seconds": elapsed}


# ---------------------------------------------------------------- supercell
def run_supercell(case, exe, timeout):
    parent = parent_structure(case, placeholder=False)
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d)
        CifWriter(parent, symprec=0.01).write_file(p / "in.cif")
        (p / "out").mkdir()
        cmd = [exe, "-i", "in.cif", "-s", "x".join(map(str, case.cell)), "-c", "no", "-m", "-n", "r1",
               "-o", "out/s"]
        t0 = time.perf_counter()
        try:
            proc = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return {"count": None, "seconds": timeout, "note": "timed out"}
        elapsed = time.perf_counter() - t0
        m = re.search(r"Combinations after merge:\s*(\d+)", proc.stdout)
        ops = re.search(r"(\d+) symmetry operation found", proc.stdout)
        if not m:
            return {"count": None, "seconds": elapsed, "note": (proc.stdout + proc.stderr)[-300:]}
        return {"count": int(m.group(1)), "seconds": elapsed, "group": int(ops.group(1)) if ops else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--enum")
    ap.add_argument("--supercell")
    ap.add_argument("--only")
    ap.add_argument("--timeout", type=float, default=1800)
    ap.add_argument("--json")
    args = ap.parse_args()
    rows = []
    for case in cases():
        if args.only and args.only not in case.name:
            continue
        row = {"case": case.name, "ours": run_ours(case, args.timeout)}
        if args.enum:
            row["enumlib"] = run_enumlib(case, args.enum, args.timeout)
        if args.supercell:
            row["supercell"] = run_supercell(case, args.supercell, args.timeout)
        counts = {k: v["count"] for k, v in row.items() if k != "case" and v["count"] is not None}
        row["agree"] = len(set(counts.values())) == 1 and len(counts) == len(row) - 1
        rows.append(row)
        cells = "  ".join(f"{k} {v['count']} ({v['seconds']:.2f} s)" + (f" [{v['note']}]" if v.get("note") else "")
                          for k, v in row.items() if k not in ("case", "agree"))
        print(f"{'OK  ' if row['agree'] else 'DIFF'} {case.name}: {cells}", flush=True)
    if args.json:
        pathlib.Path(args.json).write_text(json.dumps(rows, indent=2))
    sys.exit(0 if all(r["agree"] for r in rows) else 1)


if __name__ == "__main__":
    main()
