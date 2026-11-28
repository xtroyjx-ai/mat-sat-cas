# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Python API smoke test: the binding layer must reproduce the C++ results exactly.

Rebuilds test_equivalence's first case (2x2x2 cubic B-site cell, Goldschmidt lower bound, no
adjacent Zr4+) through the Python API, then exercises what only the Python layer can break:
Python oracles, exception propagation out of callbacks, the oracle symmetry audit, and
topology_from_pymatgen.

    PYTHONPATH=build/rel/python python tests/test_python_api.py
"""
import itertools
import math
import sys

import mat_sat_cas as msc

FAILURES = []


def check(cond, what, detail=""):
    print(("  ok   " if cond else "  FAIL ") + what + (f"  ({detail})" if detail else ""))
    if not cond:
        FAILURES.append(what)


B_SPECIES = [("Fe3+", 3, 0.645), ("Ti4+", 4, 0.605), ("Mg2+", 2, 0.720), ("Zr4+", 4, 0.720)]
MODES = [("ModeA", 0.000), ("ModeB", 0.008)]
T_EXPR = "(1.38 + 1.40) / (sqrt(2) * (mean_B_r + 1.40))"
GATE = f"0.945 - mean_Mode_strain_tol - {T_EXPR}"


def b_species():
    return [msc.SpeciesDef(s, q, {"r": r}) for s, q, r in B_SPECIES]


def mode_species():
    return [msc.SpeciesDef(s, 0, {"strain_tol": t}) for s, t in MODES]


def make_topology():
    """2x2x2 cell at quarter positions, 3 distinct neighbours per site, knob last."""
    topo = msc.CrystalTopology()
    topo.lattice_matrix = [[7.92, 0, 0], [0, 7.92, 0], [0, 0, 7.92]]
    coords = [(0.25 + 0.5 * i, 0.25 + 0.5 * j, 0.25 + 0.5 * k) for i in range(2) for j in range(2) for k in range(2)]
    sites = []
    for a, ca in enumerate(coords):
        nbrs = [msc.NeighborEdge(b, 3.96) for b, cb in enumerate(coords)
                if sum(x != y for x, y in zip(ca, cb)) == 1]
        sites.append(msc.WyckoffSite(0, list(ca), nbrs))
    sites.append(msc.WyckoffSite(1, [0.0, 0.0, 0.0], []))
    topo.sites = sites
    topo.sublattices = [
        msc.SublatticeDef("B", b_species(), list(range(8))),
        msc.SublatticeDef("Mode", mode_species(), [8], is_spatial=False),
    ]
    return topo


def configure(eng, symmetry):
    eng.add_charge_neutrality(target_net_charge=24)
    eng.add_local_pair_lock("no_adj_Zr", 4.05, lambda a, b, _d: not (a.symbol == "Zr4+" and b.symbol == "Zr4+"))
    eng.add_symbolic_interval_gate("goldschmidt_lo", GATE)
    if symmetry:
        eng.enable_space_group_symmetry_breaking(symprec=1e-3)


def brute_force(topo, extra=lambda cfg: True):
    """Pure-Python reference over all 4^8 * 2 assignments."""
    nbrs = [[e.target_site for e in topo.sites[i].neighbors] for i in range(8)]
    out = set()
    for cfg in itertools.product(range(4), range(4), range(4), range(4), range(4), range(4), range(4), range(4), range(2)):
        if sum(B_SPECIES[c][1] for c in cfg[:8]) != 24:
            continue
        if any(cfg[i] == 3 and cfg[j] == 3 for i in range(8) for j in nbrs[i]):
            continue
        r_avg = sum(B_SPECIES[c][2] for c in cfg[:8]) / 8
        t = 2.78 / (math.sqrt(2) * (r_avg + 1.40))
        if 0.945 - MODES[cfg[8]][1] - t <= 0 and extra(cfg):
            out.add(cfg)
    return out


def solve_set(eng, cap=100000):
    sols = eng.solve(max_solutions=cap)
    return {tuple(s.species_per_site) for s in sols}, sols


def main():
    print("Python API smoke test")

    # 1. Same counts as test_equivalence case 1
    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=False)
    got, sols = solve_set(eng)
    check(len(got) == 9366 and len(sols) == len(got), "no-symmetry solution count matches C++ (9366)", len(got))
    check(sols[0].symbols_per_site[8] in ("ModeA", "ModeB") and "goldschmidt_lo" in sols[0].gate_values,
          "SolvedCrystal fields round-trip")

    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=True)
    got_sym, _ = solve_set(eng)
    check(eng.num_symmetries == 47 and eng.spacegroup_symbol == "Pm-3m",
          "space group seen from Python", f"{eng.spacegroup_symbol}, {eng.num_symmetries} perms")
    check(len(got_sym) == 286, "symmetry-broken count matches C++ (286)", len(got_sym))
    st = eng.stats
    check(st.symmetry_propagations > 0 and st.leaf_symmetry_rejections == 0, "EngineStats fields readable")

    # 2. A Python oracle (at most one Ti4+) against a pure-Python brute force
    def at_most_one_ti(chosen, cpp_topo):
        ti = [i for i in range(8) if chosen[i] == 1]
        return [-cpp_topo.site_var(i, 1) for i in ti] if len(ti) > 1 else []

    topo = make_topology()
    expected = brute_force(topo, extra=lambda cfg: sum(c == 1 for c in cfg[:8]) <= 1)
    eng = msc.InorganicSatCasEngine(topo)
    configure(eng, symmetry=False)
    eng.add_full_model_oracle(at_most_one_ti)
    got, _ = solve_set(eng)
    check(got == expected, "Python oracle results equal brute force",
          f"{len(got)} vs {len(expected)}, {eng.stats.full_oracle_calls} oracle calls")

    # 3. An exception inside a Python oracle surfaces from solve() with its own type
    def broken_oracle(chosen, cpp_topo):
        raise ValueError("oracle exploded")

    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=False)
    eng.add_full_model_oracle(broken_oracle)
    try:
        eng.solve(max_solutions=5)
        check(False, "oracle exception propagates as ValueError", "no exception raised")
    except ValueError as e:
        check("oracle exploded" in str(e), "oracle exception propagates as ValueError", str(e))
    except Exception as e:  # noqa: BLE001
        check(False, "oracle exception propagates as ValueError", f"{type(e).__name__}: {e}")

    # 4. The symmetry audit catches a non-invariant oracle
    def site0_oracle(chosen, cpp_topo):
        return [-cpp_topo.site_var(0, 3)] if chosen[0] == 3 else []

    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=True)
    eng.enable_oracle_symmetry_audit(8)
    eng.add_full_model_oracle(site0_oracle)
    try:
        eng.solve(max_solutions=100000)
        check(False, "audit flags non-invariant Python oracle", "no exception raised")
    except RuntimeError as e:
        check("not symmetry-invariant" in str(e), "audit flags non-invariant Python oracle")

    # 4b. An engine whose oracle reaches the engine again (a reference cycle through C++) must be
    # garbage-collected, or every such engine leaks its whole solver state
    import gc
    import weakref

    class Sentinel:
        pass

    def build_cycle():
        sentinel, holder = Sentinel(), {}

        def oracle(chosen, cpp_topo):
            _ = holder["eng"], sentinel
            return []

        eng = msc.InorganicSatCasEngine(make_topology())
        holder["eng"] = eng
        configure(eng, symmetry=False)
        eng.add_full_model_oracle(oracle)
        eng.solve(max_solutions=3)
        return weakref.ref(sentinel)

    ref = build_cycle()
    gc.collect()
    check(ref() is None, "engine <-> Python oracle reference cycle is garbage-collected")

    # 4c. A finalizer inside a collected cycle calls solve(): after tp_clear the engine must have
    # dropped its oracle closures (they borrow the Python callables being freed), not crash
    class Finalizer:
        def __init__(self, eng):
            self.eng = eng

        def __del__(self):
            self.eng.solve(max_solutions=1)

    def build_finalizer_cycle():
        holder = {}
        eng = msc.InorganicSatCasEngine(make_topology())
        configure(eng, symmetry=False)
        eng.add_full_model_oracle(lambda chosen, cpp_topo: (holder, [])[1])
        holder["f"] = Finalizer(eng)
        holder["eng"] = eng

    build_finalizer_cycle()
    gc.collect()
    check(True, "finalizer calling solve() during cycle collection does not crash")

    # 5. topology_from_pymatgen reproduces the hand-built counts
    try:
        from pymatgen.core import Lattice, Structure
    except ImportError:
        print("  skip topology_from_pymatgen (pymatgen not installed)")
    else:
        cell = Structure(Lattice.cubic(3.96), ["Fe"], [[0.5, 0.5, 0.5]]) * (2, 2, 2)
        for symmetry, want in ((False, 9366), (True, 286)):
            topo = msc.topology_from_pymatgen(
                cell, sublattice_species={"B": b_species()}, site_sublattice_labels=["B"] * 8,
                neighbor_cutoff_A=4.05, extra_virtual_sublattices={"Mode": mode_species()})
            eng = msc.InorganicSatCasEngine(topo)
            configure(eng, symmetry=symmetry)
            got, _ = solve_set(eng)
            check(len(got) == want, f"topology_from_pymatgen count ({'sym' if symmetry else 'no sym'})",
                  f"{len(got)} vs {want}")

    # 6. CIF export round trip (solution_to_pymatgen / solution_to_cif)
    try:
        from pymatgen.core import Lattice, Structure
        from pymatgen.io.cif import CifParser
    except ImportError:
        print("  skip CIF export and R3c checks (pymatgen not installed)")
    else:
        import collections
        topo = make_topology()
        eng = msc.InorganicSatCasEngine(topo)
        configure(eng, symmetry=False)
        sols = eng.solve(max_solutions=50)
        sol = next(s for s in sols if len(set(s.symbols_per_site[:8])) > 1)  # A doped one
        struct = msc.solution_to_pymatgen(sol, eng.topology)
        expected = collections.Counter(s.rstrip("+-0123456789") for s in sol.symbols_per_site[:8])
        got = collections.Counter(sp.symbol for site in struct for sp in site.species)
        check(got == expected and len(struct) == 8, "solution_to_pymatgen: one atom per spatial site, right species",
              dict(got))
        check(struct.properties["mat_sat_cas_knobs"] == {"Mode": sol.symbols_per_site[8]},
              "knob choice kept in structure.properties, not as an atom")
        text = msc.solution_to_cif(sol, eng.topology)
        parsed = CifParser.from_str(text).parse_structures(primitive=False)[0]
        check(parsed.composition.element_composition == struct.composition.element_composition
              and abs(parsed.lattice.a - 7.92) < 1e-6 and "# knob Mode = " in text,
              "CIF round trip: composition, lattice and knob comment survive")
        present = sol.symbols_per_site[0]
        dropped = msc.solution_to_pymatgen(sol, eng.topology, species_map={present: None})
        check(len(dropped) == 8 - sol.symbols_per_site[:8].count(present), "species_map=None omits sites (e.g. vacancies)")
        try:
            msc.solution_to_pymatgen(sol, eng.topology, species_map={present: "Qq"})
            check(False, "non-chemical symbols raise ValueError")
        except ValueError as e:
            check("species_map" in str(e), "non-chemical symbols raise ValueError with a hint")
        try:  # Looks like an ion, but Qq is no element
            msc.solution_to_pymatgen(sol, eng.topology, species_map={present: "Qq3+"})
            check(False, "non-element ion labels raise ValueError")
        except ValueError as e:
            check("species_map" in str(e), "non-element ion labels (Qq3+) raise ValueError with a hint")
        # A line break in a name would end the '#' comment and inject CIF data
        bad = msc.CrystalTopology()
        bad.lattice_matrix = topo.lattice_matrix
        bad.sites = topo.sites
        bad.sublattices = [topo.sublattices[0],
                           msc.SublatticeDef("Mode\n_cell_length_a 99", mode_species(), [8], is_spatial=False)]
        try:
            msc.solution_to_cif(sol, bad)
            check(False, "line breaks in CIF comment fields raise ValueError")
        except ValueError:
            check(True, "line breaks in CIF comment fields raise ValueError")

        # 7. Polar R3c BiFeO3 (Kubel & Schmid 1990): fixed one-species Bi and O sublattices make the
        # engine's symmetry detection see R3c; the Fe sublattice alone is centrosymmetric
        r3c = Structure.from_spacegroup("R3c", Lattice.hexagonal(5.57874, 13.8688), ["Bi", "Fe", "O"],
                                        [[0, 0, 0], [0, 0, 0.22077], [0.4428, 0.0187, 0.9520]])
        prim = r3c.get_primitive_structure()
        labels = [site.specie.symbol for site in prim]
        species = {"Bi": [msc.SpeciesDef("Bi3+", 3, {})], "O": [msc.SpeciesDef("O2-", -2, {})],
                   "Fe": [msc.SpeciesDef("Fe3+", 3, {}), msc.SpeciesDef("Ti4+", 4, {})]}
        full = msc.InorganicSatCasEngine(msc.topology_from_pymatgen(
            prim, sublattice_species=species, site_sublattice_labels=labels, neighbor_cutoff_A=4.1))
        full.enable_space_group_symmetry_breaking(symprec=1e-3)
        fe_only = prim.copy()
        fe_only.remove_species(["Bi", "O"])
        fe = msc.InorganicSatCasEngine(msc.topology_from_pymatgen(
            fe_only, sublattice_species={"Fe": species["Fe"]}, site_sublattice_labels=["Fe"] * len(fe_only),
            neighbor_cutoff_A=4.1))
        fe.enable_space_group_symmetry_breaking(symprec=1e-3)
        check(full.spacegroup_symbol == "R3c" and fe.spacegroup_symbol != "R3c",
              "fixed Bi/O sublattices give polar R3c; Fe alone does not",
              f"with Bi/O: {full.spacegroup_symbol}, Fe only: {fe.spacegroup_symbol}")

    # 8. 64 species on one sublattice: the top bit of the 64-bit species mask is a real species
    def wide_topology(n):
        t = msc.CrystalTopology()
        t.lattice_matrix = [[4, 0, 0], [0, 4, 0], [0, 0, 4]]
        t.sites = [msc.WyckoffSite(0, [0, 0, 0], [msc.NeighborEdge(1, 2.0)]),
                   msc.WyckoffSite(0, [0.5, 0, 0], [msc.NeighborEdge(0, 2.0)])]
        t.sublattices = [msc.SublatticeDef(
            "B", [msc.SpeciesDef(f"S{k}", (k % 7) - 3, {"r": 0.5 + 0.01 * k}) for k in range(n)], [0, 1])]
        return t
    q = [(k % 7) - 3 for k in range(64)]
    r = [0.5 + 0.01 * k for k in range(64)]
    for gate in (None, "1.12 - mean_B_r"):  # The gate leaves only pairs near species 63
        eng = msc.InorganicSatCasEngine(wide_topology(64))
        eng.add_charge_neutrality(target_net_charge=0)
        if gate:
            eng.add_symbolic_interval_gate("g", gate)
        got, _ = solve_set(eng)
        want = {(a, b) for a, b in itertools.product(range(64), repeat=2)
                if q[a] + q[b] == 0 and (gate is None or 1.12 - (r[a] + r[b]) / 2 <= 0)}
        check(got == want and any(63 in c for c in got), f"64 species, gate {gate}: matches brute force",
              f"{len(got)} vs {len(want)}")
    try:
        msc.InorganicSatCasEngine(wide_topology(65))
        check(False, "65 species on one sublattice rejected")
    except ValueError:
        check(True, "65 species on one sublattice rejected")

    # 9. Python cannot reach into a running engine (audit M-02)
    import threading
    import time
    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=False)
    t = eng.topology
    t.sites = []  # A copy: used to make the next solve() read out of bounds
    check(len(eng.topology.sites) == 9 and len(eng.solve(max_solutions=3)) == 3,
          "editing engine.topology does not affect the engine")
    seen = {}

    def edits_its_topology(chosen, topo):
        seen["topo"] = topo
        topo.sites = []
        return []
    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=False)
    eng.add_full_model_oracle(edits_its_topology)
    check(len(eng.solve(max_solutions=5)) == 5, "an oracle editing its topology argument does not affect the engine")

    def busy_error(fn):
        try:
            fn()
        except Exception as e:  # nanobind maps std::logic_error to RuntimeError
            return "busy" in str(e)
        return False
    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=False)
    eng.add_full_model_oracle(lambda chosen, topo: eng.solve(max_solutions=1) and [])
    check(busy_error(lambda: eng.solve(max_solutions=3)), "solve() from inside an oracle raises")

    started = threading.Event()

    def slow(chosen, topo):
        started.set()
        time.sleep(0.3)  # Releases the GIL while the engine is mid-solve
        return []
    eng = msc.InorganicSatCasEngine(make_topology())
    configure(eng, symmetry=False)
    eng.add_full_model_oracle(slow)
    worker = threading.Thread(target=lambda: eng.solve(max_solutions=2))
    worker.start()
    started.wait(10)
    second_solve = busy_error(lambda: eng.solve(max_solutions=1))
    second_setup = busy_error(lambda: eng.add_charge_neutrality(target_net_charge=24))
    worker.join()
    check(second_solve and second_setup, "a second thread cannot solve or add constraints mid-solve")

    if FAILURES:
        print(f"{len(FAILURES)} FAILED")
        sys.exit(1)
    print("ALL PYTHON API TESTS PASSED")


if __name__ == "__main__":
    main()
