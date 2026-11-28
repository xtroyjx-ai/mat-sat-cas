# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Native HelicityStiffnessOracle vs the example's pure-Python reference oracle.

  1. Per configuration: relative stiffness along a, b, c agrees to 1e-9 on random 4x2x2
     assignments (shares no code: numpy eigendecomposition vs grounded Cholesky in C++).
  2. Whole searches on the 2x2x2 and 4x2x2 cells: identical solution sets for the Python oracle,
     the native oracle, and the native oracle with partial-assignment pruning (pruning must not
     change the answer, only how early bad subtrees are cut).

    PYTHONPATH=build/rel/python python tests/test_stiffness_oracle.py
"""
import importlib.util
import pathlib
import sys

import numpy as np
from pymatgen.core import Lattice, Structure

import mat_sat_cas as msc

ROOT = pathlib.Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("bfo", ROOT / "python/mat_sat_cas/examples/bfo_spiral_wave.py")
bfo = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bfo)

FAILURES = []


def check(cond, what, detail=""):
    print(("  ok   " if cond else "  FAIL ") + what + (f"  ({detail})" if detail else ""))
    if not cond:
        FAILURES.append(what)


def solution_set(sols):
    return {tuple(s.species_per_site) for s in sols}


def main():
    print("Native stiffness oracle vs Python reference")

    # 1. Per-configuration agreement on 4x2x2
    _, engine, _ = bfo.run(use_native=True, max_solutions=1, verbose=False)
    cell = Structure(Lattice.rhombohedral(a=3.96, alpha=89.4), ["Fe"], [[0.5, 0.5, 0.5]]) * (4, 2, 2)
    bond_i, bond_j, bond_delta = bfo.extract_periodic_bonds(cell, cutoff_A=4.1)
    # Rebuild the native oracle on the same topology and weights the example uses
    topo = engine.topology
    pair_weight = np.array(bfo.PAIR_WEIGHT)
    native = msc.InorganicSatCasEngine(topo).add_helicity_stiffness_oracle(
        "B", pair_weight.tolist(), [(int(i), int(j), *map(float, d)) for i, j, d in zip(bond_i, bond_j, bond_delta)],
        "Strain", "min_rho_rel")
    rho_bulk = bfo.compute_helicity_modulus(np.zeros(16, dtype=np.int64), bond_i, bond_j, bond_delta, pair_weight, 16)
    rng = np.random.default_rng(5)
    worst = 0.0
    for _ in range(3000):
        spatial = rng.integers(0, 4, size=16)
        full = list(map(int, spatial)) + [0]
        py = bfo.compute_helicity_modulus(spatial, bond_i, bond_j, bond_delta, pair_weight, 16) / rho_bulk
        nat = np.array(native.relative_stiffness(full))
        worst = max(worst, float(np.max(np.abs(py - nat))))
    check(worst < 1e-9, "relative stiffness agrees on 3,000 random 4x2x2 assignments", f"max |diff| = {worst:.2e}")

    # 1a. Four-state extraction: energies of a known Heisenberg model (J_ij plus couplings of i and
    # j to a fixed spectator spin, which must cancel) give back J_ij, also for unequal spins
    def heisenberg(si, sj, j_ij, j_ik, j_jk, s_k, e0):
        return j_ij * si * sj + j_ik * si * s_k + j_jk * sj * s_k + e0
    for s_i, s_j, j_true in ((2.5, 1.0, 3.7), (1.0, 1.0, 12.0), (2.5, 2.5, 5.3), (2.5, 1.0, -0.8)):
        args = (j_true, 1.9, -0.6, 2.5, -1234.5)
        e = [heisenberg(a * s_i, b * s_j, *args) for a, b in ((1, 1), (-1, -1), (1, -1), (-1, 1))]
        got = bfo.four_state_exchange(*e, s_i, s_j)
        check(abs(got - j_true) < 1e-9, f"four-state J recovered for S = ({s_i}, {s_j}), J = {j_true}",
              f"got {got}")
    e = [heisenberg(a * 2.5, b * 1.0, 3.7, 0, 0, 0, 0) for a, b in ((1, 1), (-1, -1), (1, -1), (-1, 1))]
    # Two periodic bonds between i and j (small cell): the energies carry 2 J, n_bonds=2 recovers J
    e2 = [2 * heisenberg(a * 2.5, b * 1.0, 3.7, 0, 0, 0, 0) for a, b in ((1, 1), (-1, -1), (1, -1), (-1, 1))]
    check(abs(bfo.four_state_exchange(*e2, 2.5, 1.0, n_bonds=2) - 3.7) < 1e-12,
          "four-state J with two periodic bonds between the pair (n_bonds=2)")
    check(abs((e[0] + e[1] - e[2] - e[3]) / (4 * 2.5 ** 2) - 3.7) > 1,
          "Eq. 7's 4 S^2 would be wrong for Fe-Ni (the case four_state_exchange corrects)")

    # 1c. Lemma fuzzing (ground truth for the oracle's clauses): every assignment a clause forbids
    # must really be rejected, judged by the stiffness alone with no clause logic. Run with the
    # example's weights and with W(Ni,Ni) = 0, where a cut can come from Ni-Ni bonds instead of
    # d0 ions (the d0-only clause used to forbid stiff crystals there)
    requirements = [sl for sl in topo.sublattices if sl.name == "Strain"][0].species
    req = [sp.props["min_rho_rel"] for sp in requirements]
    knob_site = 16
    var_of = {topo.site_var(i, s): (i, s) for i in range(17) for s in range(len(topo.sublattices[topo.sites[i].sublattice_id].species))}
    weak_ni = pair_weight.copy()
    weak_ni[1, 1] = 0.0

    def weights(j_feni, j_nini):
        J = bfo.J_MATRIX.copy()
        J[0, 1] = J[1, 0] = j_feni
        J[1, 1] = j_nini
        return J * np.outer(bfo.SPINS, bfo.SPINS)
    # Couplings the example used to refuse: no species dominates (Ni-Ni above Fe-Ni, or Fe-Ni
    # above Fe-Fe), and W(Fe,Ni) above (W(Fe,Fe) + W(Ni,Ni)) / 2
    no_dominant = weights(5.94, 15.0)
    fe_ni_above_mean = weights(11.03, 15.0)
    fe_ni_above_fe_fe = weights(13.66, 23.0)
    for label, w in (("example weights", pair_weight), ("W(Ni,Ni) = 0", weak_ni),
                     ("Ni-Ni above Fe-Ni", no_dominant), ("W(Fe,Ni) above the mean", fe_ni_above_mean),
                     ("W(Fe,Ni) above W(Fe,Fe)", fe_ni_above_fe_fe)):
        oracle = msc.InorganicSatCasEngine(topo).add_helicity_stiffness_oracle(
            "B", w.tolist(), [(int(i), int(j), *map(float, d)) for i, j, d in zip(bond_i, bond_j, bond_delta)],
            "Strain", "min_rho_rel")

        def rejected(full, oracle=oracle):
            rel = min(oracle.relative_stiffness(full))
            return rel <= 1e-9 or rel < req[full[knob_site]]

        def forbidden(clause, base):
            """Assignments the clause forbids: every other site filled with one species (each species
            in turn; with a dominant species one of these is the stiffest), with the easiest knob
            unless the clause fixes it, then random ones. Clause literals are -var: var stays true."""
            fixed = dict(var_of[-lit] for lit in clause)
            easy = fixed.get(knob_site, int(np.argmin(req)))
            out = [[fixed.get(i, s) for i in range(16)] + [easy] for s in range(4)]
            for _ in range(8):
                out.append([fixed.get(i, int(rng.integers(0, 4))) for i in range(16)] +
                           [fixed.get(knob_site, int(rng.integers(0, len(req))))])
            return out

        bad = full_checked = partial_checked = 0
        cut_hits = 0
        for trial in range(1500):
            # Bias towards Ni and d0 so percolation cuts are common
            spatial = rng.choice(4, size=16, p=[0.35, 0.35, 0.15, 0.15])
            full = list(map(int, spatial)) + [int(rng.integers(0, len(req)))]
            clause = oracle.conflict_clause(full, topo)
            if clause:
                cut_hits += min(oracle.relative_stiffness(full)) <= 1e-9
                bad += not rejected(full)
                for cand in forbidden(clause, full):
                    bad += not rejected(cand)
                    full_checked += 1
            # Partial: knob fixed, some sites decided, the rest open
            domains = [(1 << int(s)) if rng.random() < 0.6 else 0b1111 for s in spatial]
            domains.append(1 << full[knob_site])
            pclause = oracle.partial_clause(domains, topo)
            if pclause:
                for cand in forbidden(pclause, full):
                    bad += not rejected(cand)
                    partial_checked += 1
        check(bad == 0 and full_checked > 0 and partial_checked > 0 and cut_hits > 0,
              f"lemma fuzzing ({label}): every forbidden assignment is really rejected",
              f"{full_checked} full-clause and {partial_checked} partial-clause checks, {cut_hits} cuts, {bad} wrong")

        # The variational gate's bound must hold for these couplings too: min rho_rel <= mean v
        v = bfo.variational_weights(w)
        worst_gap = max(min(oracle.relative_stiffness(list(map(int, sp)) + [0])) - float(np.mean(v[sp]))
                        for sp in (rng.choice(4, size=16, p=[0.4, 0.3, 0.15, 0.15]) for _ in range(2000)))
        check(worst_gap <= 1e-12, f"variational bound holds ({label})", f"max(rho_rel - mean v) = {worst_gap:.3g}")

    # 1b. Input validation at the Python boundary (audit #2 S-02, M-02)
    def raises(fn):
        try:
            fn()
        except ValueError:
            return True
        return False

    check(raises(lambda: native.relative_stiffness([])), "relative_stiffness([]) raises ValueError")
    check(raises(lambda: native.relative_stiffness([999999] * 17)), "out-of-range species index raises ValueError")
    check(raises(lambda: native.relative_stiffness([0] * 65)), "species vector longer than the topology raises ValueError")
    bonds = [(int(i), int(j), *map(float, d)) for i, j, d in zip(bond_i, bond_j, bond_delta)]
    for bad_tol in (-1.0, float("nan")):
        check(raises(lambda: msc.InorganicSatCasEngine(topo).add_helicity_stiffness_oracle(
            "B", pair_weight.tolist(), bonds, "Strain", "min_rho_rel", zero_tol=bad_tol)),
            f"zero_tol={bad_tol} rejected")
    # Odd period: 3x2x2 has an odd ring along a, so the AFM -> FM mapping does not exist
    _, eng322, _ = bfo.run(use_native=False, max_solutions=1, verbose=False, cell=(4, 2, 2))
    odd = Structure(Lattice.rhombohedral(a=3.96, alpha=89.4), ["Fe"], [[0.5, 0.5, 0.5]]) * (3, 2, 2)
    oi, oj, od = bfo.extract_periodic_bonds(odd, cutoff_A=4.1)
    odd_topo = msc.topology_from_pymatgen(
        odd, sublattice_species={"B": [msc.SpeciesDef(n, q, {}) for n, q in
                                       (("Fe3+", 3), ("Ni2+", 2), ("Ti4+", 4), ("Zr4+", 4))]},
        site_sublattice_labels=["B"] * len(odd),
        neighbor_cutoff_A=4.1,
        extra_virtual_sublattices={"Strain": [msc.SpeciesDef("S", 0, {"min_rho_rel": 0.3})]})
    odd_bonds = [(int(i), int(j), *map(float, d)) for i, j, d in zip(oi, oj, od)]
    check(raises(lambda: msc.InorganicSatCasEngine(odd_topo).add_helicity_stiffness_oracle(
        "B", pair_weight.tolist(), odd_bonds, "Strain", "min_rho_rel")), "non-bipartite 3x2x2 bond graph rejected")
    check(not raises(lambda: msc.InorganicSatCasEngine(odd_topo).add_helicity_stiffness_oracle(
        "B", pair_weight.tolist(), odd_bonds, "Strain", "min_rho_rel", require_bipartite=False)),
        "require_bipartite=False allows it (ferromagnetic models)")
    del eng322

    # 2. Identical answers for Python, native, native + partial pruning, compared as complete sets.
    # 2x2x2 uses the example's couplings; 4x2x2 uses the 2026-11-27 placeholders (10,393 crystals in
    # ~13 s), since the example's estimates give ~180,000 there, too slow for a test run per mutant
    example_weight = bfo.PAIR_WEIGHT
    placeholder_weight = np.array([[5.30, 2.20, 0, 0], [2.20, 1.50, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]) \
        * np.outer(bfo.SPINS, bfo.SPINS)
    for cell_shape, cap, weight in (((2, 2, 2), 10**9, example_weight), ((4, 2, 2), 10**9, placeholder_weight)):
        bfo.PAIR_WEIGHT = weight
        results = {}
        for label, kwargs in (("python", dict(use_native=False)),
                              ("native", dict(use_native=True, prune_partial=False)),
                              ("native+partial", dict(use_native=True, prune_partial=True))):
            if label == "python" and cell_shape == (4, 2, 2):
                continue  # ~36 s; the per-configuration check above already covers 4x2x2 verdicts
            sols, eng, counts = bfo.run(max_solutions=cap, verbose=False, cell=cell_shape, **kwargs)
            results[label] = (solution_set(sols), counts, eng.stats.full_oracle_calls)
        base_label = "python" if "python" in results else "native"
        base = results[base_label][0]
        for label, (sols, counts, calls) in results.items():
            check(sols == base, f"{cell_shape} {label}: same solutions as {base_label}",
                  f"{len(sols)} solutions, {calls} oracle calls")
        if "native+partial" in results:
            pruned = results["native+partial"][1].get("partial_pruned", 0)
            check(pruned > 0 or cell_shape == (2, 2, 2), f"{cell_shape} partial pruning active", f"{pruned} subtrees pruned")
    bfo.PAIR_WEIGHT = example_weight

    # 3. Couplings the example used to refuse now run, with identical answers from all three oracles
    for label, w in (("Ni-Ni above Fe-Ni", no_dominant), ("W(Fe,Ni) above the mean", fe_ni_above_mean),
                     ("W(Fe,Ni) above W(Fe,Fe)", fe_ni_above_fe_fe)):
        bfo.PAIR_WEIGHT = w
        sets = {}
        for kind, kwargs in (("python", dict(use_native=False)), ("native", dict(use_native=True, prune_partial=False)),
                             ("native+partial", dict(use_native=True, prune_partial=True))):
            sols, _, _ = bfo.run(max_solutions=10**9, verbose=False, cell=(2, 2, 2), **kwargs)
            sets[kind] = solution_set(sols)
        same = sets["python"] == sets["native"] == sets["native+partial"]
        check(same and len(sets["python"]) > 0, f"(2, 2, 2) {label}: runs, same solutions from all three oracles",
              f"{len(sets['python'])} solutions")
    bfo.PAIR_WEIGHT = example_weight

    if FAILURES:
        print(f"{len(FAILURES)} FAILED")
        sys.exit(1)
    print("ALL STIFFNESS ORACLE TESTS PASSED")


if __name__ == "__main__":
    main()
