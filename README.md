# mat-sat-cas

Inverse design of doped inorganic crystals: a CDCL SAT solver (CaDiCaL) enumerates site
occupations, sound interval arithmetic prunes them against symbolic property gates, and
space-group symmetry breaking (spglib) returns one representative per symmetry-distinct crystal.

## Install

```bash
pip install .                 # core engine
pip install ".[pymatgen]"     # + pymatgen helpers, CIF export and the BiFeO3 example
```

Building from source needs a C++20 compiler (GCC 12+ or Clang 15+), CMake >= 3.25, `make`, the
Boost headers (e.g. `apt install libboost-dev`), git, and network access on the first build:
SymEngine, spglib, CaDiCaL and nanobind are fetched at pinned commits and linked statically
(the first build takes several minutes). An existing SymEngine or spglib is used instead if
`CMAKE_PREFIX_PATH` points at it.

## Quick look

```python
import mat_sat_cas as msc
# Build a topology by hand or from pymatgen (msc.topology_from_pymatgen), then:
engine = msc.InorganicSatCasEngine(topology)
engine.add_charge_neutrality(target_net_charge=0)
engine.add_symbolic_interval_gate("tolerance", "0.88 - (1.17 + 1.40) / (sqrt(2) * (mean_B_r + 1.40))")
engine.enable_space_group_symmetry_breaking()
for i, sol in enumerate(engine.solve(max_solutions=10)):
    msc.solution_to_cif(sol, engine.topology, f"motif_{i:03d}.cif")  # open in VESTA
```

A complete worked example (doped BiFeO3, spin-stiffness oracle, CIF export of whole perovskites
with Bi and O) is `python/mat_sat_cas/examples/bfo_spiral_wave.py`:

```bash
python -m mat_sat_cas.examples.bfo_spiral_wave --max-solutions 20 --cif-dir motifs/
```

Its physical parameters and their provenance are in `docs/physics_dossier.yaml`; several are
placeholders, so treat the example as a demonstration of the engine, not as predictions.
How far the BiFeO3 work has got, and what would make it predictive: `docs/BiFeO3_status.md`.
Instructions for the DFT calculations it still needs: `docs/dft_protocol.md` (cells in `dft/`).

## How it compares

Against enumlib and supercell (`benchmarks/README.md`): identical counts everywhere they all run;
slower than both for listing every arrangement; faster when constraints prune most of the space
(BiFeO3 example: 13 s vs at least 32 s for enumerate-then-filter).

## Development

```bash
cmake -S . -B build/rel -DMAT_SAT_CAS_BUILD_PYTHON=ON -DPython_EXECUTABLE=$(which python)
cmake --build build/rel -j4
ctest --test-dir build/rel -j4          # 7 suites
python3 tests/mutation_check.py         # mutation testing of the suites themselves
```

`TODO.md` tracks open work and decisions.

## Acknowledgements

Developed by Troy Jacobs with AI assistance: Gemini 4 (Google) reviewed and audited the code and
contributed to the BiFeO3 example and the pymatgen helpers; Claude (Anthropic) wrote and tested
much of the implementation.

## Licence

Copyright (C) 2026 Troy Jacobs

GNU LGPL v3 or later (`COPYING.LESSER`, which builds on the GPL v3 text in `COPYING`).
In short: you can import and use mat-sat-cas from code under any licence, including closed-source
code; if you distribute a modified version of mat-sat-cas itself, those modifications must be
released under the LGPL too.

Binary builds statically include SymEngine, spglib, CaDiCaL, nanobind and Boost headers under
their own permissive licences; their notices are in `THIRD_PARTY_LICENSES` and ship inside every
wheel.
