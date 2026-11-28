# mat_sat_cas — status & backlog

Ordered by dependency: each item only relies on items above it. Work top to bottom.

## Phase 1 — C++ core soundness (no Python needed)
- [x] 1. Exact interval constants: decimal literals parsed as exact rationals, every constant
      enclosed in an interval verified by exact rational comparison, exact checks for -1 and
      the 1/2, 3/2 exponents (`tests/test_interval_vm.cpp`)
- [x] 2. Rigorous transcendental rounding: glibc 2.41 bounds missed the true value for ~1.5-5% of
      exp/sin/cos arguments; transcendental bounds are widened `kTranscUlps = 4` ulps and clamped
      to the function range. Assumption: libm error < 4 ulps
- [x] 2a. Interval rounding rebuilt (`types.hpp`): GCC reordered arithmetic across Boost's rounding
      mode switches (GCC bug 34678), so the engine computed e.g. frac = 2/5 as the point
      [0.40000000000000002, 0.40000000000000002], whose lower bound exceeds 2/5. The FPU now stays
      in round-upward throughout (Boost "opp" arithmetic, sqrt lower bound = predecessor of the
      upward result, transcendentals widened); the engine sets the mode once per evaluation
      (`RoundUpwardScope`, aborts if missing). Also the 14(a) speed-up: random differential test
      15.3 s -> 4.1 s. Verified against SymEngine exact rationals on 2,000 random gates
- [x] 3. Symmetry-invariance guard: pair-lock clause set checked under every permutation on solve()
      (re-armed when a lock is added later); oracle clauses validated; opt-in oracle symmetry audit
- [x] 4. Large-cell check A: 300 solutions of a 4x4x4 problem re-verified independently
- [x] 5. Large-cell check B: Burnside counts match on 3x3x3 (264) and 4x4x4 (4,114); spglib group
      equals an independently generated group (`tests/test_large_cells.cpp`)
- [x] 5a. Lex-order decisions under symmetry breaking (was >40 s for 20 solutions on 4x4x4)
- [x] 5b. Audit fixes (external audit, triaged; failing test written first for each where possible):
      M-01 outward-rounded 1/N scale factor; M-02 sqrt/log/real-power domain rule unified (any
      out-of-domain part -> no claim); M-03 CaDiCaL `chrono` off, aux variables filtered from fixed
      assignments, level-0 domain rebuild; M-04 Cartesian site matching, one-to-one check, throw on
      spglib failure or bad symprec; M-05 constant / exponent range checks, NaN properties rejected;
      M-06 pair-lock rules applied in both orders, self-image bonds become single-site bans,
      invariance re-check after late locks; S-01 limits on observables (32), VM stack (64), nesting
      (128), expression size (16 KiB); S-03 topology validation at engine construction; S-04 decimal
      exponent bounds (a 12-byte "1e999999999" used to hang); S-06 RAII spglib dataset; P-02
      charge-table size cap. (S-02 was already fixed in Phase 2.)
- [x] 5c. Second external audit (2026-11-26), triaged; failing test first where testable:
      M-01 NaN no longer laundered into a bound by range clamping (exp/sin/cos of log(0)-log(0));
      M-02 stiffness oracle validates zero_tol, requirements and bipartiteness, prunes partial
      assignments only beyond a 1e-9 slack, never on a failed Cholesky, and the symmetry audit now
      covers partial checkers; M-03 backtrack keeps root restrictions; M-04 pair locks read edges
      both ways, longest sublattice-name prefix wins ("B_oct" vs "B"); M-05 round-upward scope
      narrowed to the 1/N division, large-argument sin/cos tested; S-01 INT_MIN literals rejected;
      S-02 bounds checks on relative_stiffness; S-03 tp_clear drops C++ closures first and checks
      inst_ready; S-04 callbacks short-circuit once an error is pending (the GIL half was wrong:
      nanobind's ~python_error takes the GIL itself); S-05 number literals reach SymEngine as opaque
      symbols, so parse-time integer-power folding (2^10000000 hung) cannot happen; the compiler
      folds constants exactly under size limits; S-06 time limit validated / capped, charge-table
      size bounded by its true auxiliary count; S-07 duplicate sublattice names rejected,
      -ffp-model=strict only if supported; P-01 per-component bond buckets, explicit reference
      policy for the topology; P-02 deadline also checked between solutions; P-03 prlimit instead
      of preexec_fn in the threaded mutation runner. Found on the way: POW_REAL took its exponent
      index after compiling the base, wrong whenever the base is a constant (latent until S-05)
- [x] 5d. Third external audit (release candidate, 2026-11-26), triaged; failing test first:
      M-01 (real, High) x^0 and x^1 fell through to POW_REAL once literals became opaque (S-05):
      "x^0 - 0.5" and "(x-1)^1 + 0.5" accepted every crystal, and the Jacobian of x^2 had no
      claim for negative x (NaN branching score); now compiled exactly, x^0 of an undefined base
      makes no claim, NaN scores are guarded. M-02 (real) "__c0 - 5" silently evaluated to 0:
      identifiers starting with "__" are reserved. M-03 enabling symmetry breaking twice now
      throws; the dirty-flag half is defence in depth (CaDiCaL backtracks to level 0 after every
      solve, which already marks it dirty; equivalent mutant documented). S-01 SymEngine fallback
      installs into lib/ (GNUInstallDirs picks lib64 on RHEL/manylinux), Boost include from
      Boost::headers; the WITH_BFD/MPFR/FLINT/LLVM part was wrong (all default off in v0.14.0, no
      auto-detection). S-02 CIF comment fields reject line breaks / NUL; "Qq3+" gets the
      species_map hint; duplicate sublattice names were already rejected in C++. S-03
      relative_stiffness requires the exact length; nanobind pinned to 2.2.0 in pyproject so pip
      builds match the FetchContent pin. P-01 duplicate declaration removed. Tests added: chunked
      solve(7) enumeration equals single-shot, gate added between solve() calls, 64 species on one
      sublattice (bit 63) against brute force, 65 rejected
- [x] 5e. Rest of that audit's test plan, in `test_large_cells`: reference groups built from
      International Tables operations by Cartesian position matching (no spglib), equal to the
      engine's permutation sets, with Burnside orbit counts matching: hexagonal 3x3x3 P6/mmm
      (gamma = 120 deg, 648 operations, 10,020 orbits) and polar non-symmorphic R3c BiFeO3, 2x2x2
      rhombohedral cell with fixed Bi/O (48 = 6 x 8 operations, 3,589 orbits). Vacancies on A, B
      and O of a 2x2x1 perovskite at once, with a cross-sublattice gate and lock: 11,256 crystals
      equal to brute force; with symmetry, the 451 lex-min orbit representatives. (P6/mmm instead
      of the suggested P6_3/mmc: same 120-degree metric, one site per cell keeps the reference
      group simple; R3c already covers non-symmorphic operations.) New mutants: lattice passed to
      spglib untransposed (only these non-orthogonal cases catch it), one spglib type for all
      sublattices
- [x] 5f. Fourth external audit (2026-11-27), all findings confirmed and fixed:
      M-01 the percolation-cut (Mode A) clause blocked only d0 sites even when the cut came from
      a zero coupling between magnetic species (e.g. W(Ni,Ni) = 0): now the oracle re-checks with
      every other site set to Fe and otherwise blocks the non-Fe sites (sound by monotonicity;
      knob left out, a cut is rejected whatever it says); same change in the Python reference
      oracle. M-02 engine.topology was a live, writable alias (emptying its sites segfaulted
      solve()): Python now gets copies, oracles share one; a busy flag makes solve() and every
      setup method throw logic_error during a solve (re-entry from an oracle, or a second
      thread). S-01 internal checks that every lazy reason clause is falsified apart from its
      literal, and that the model matches the propagator's domains (never fired in any suite).
      T-01 lemma fuzzing in test_stiffness_oracle: ~23,000 assignments forbidden by full and
      partial clauses, each confirmed rejected by the stiffness alone, with the example's
      weights and with W(Ni,Ni) = 0 (the old Mode A gives 324 wrong verdicts there); new
      conflict_clause() / partial_clause() bindings for it. N-01 comments fixed: what "no claim"
      means once abs/square/exp follow an undefined operation, "symmetry-distinct" (not
      Pareto-distinct), the one-directional charge-encoding wire. 6 new mutants, all killed
- [x] 6. Cross-checked against enumlib and supercell (`benchmarks/`, 2026-11-27): identical
      counts on all 11 cases they complete. Plain enumeration: mat-sat-cas is usually slowest.
      Constrained BiFeO3 search: 13.0 s vs >= 31.6 s for enumlib + filtering 2.77 M arrangements,
      same 10,393 crystals. enumlib crashes on three mixed sublattices (labelling-table
      overflow) and returns 0 for a single-label composition
- [x] 6a. Portability: Clang 19 (local, everything rebuilt with it): 7/7 suites pass, no warnings
      in project code, -ffp-model=strict and -frounding-math applied. ASan + UBSan (Clang 19,
      local): 5/5 C++ suites pass with no reports. `.github/workflows/ci.yml` runs Linux x86-64
      GCC 14, Linux x86-64 Clang 18 + ASan/UBSan, native Linux ARM64 GCC 14 and macOS ARM64
      (Apple Clang); actions pinned to commit SHAs. ARM64 Linux (Debian 13, GCC 14.2, QEMU
      emulation in Docker, everything built from source incl. SymEngine): 7/7 suites pass, the
      interval suite included; a probe confirms the rounding mode is restored at every step
      (import, solve, inside Python oracles, after an oracle exception). Under QEMU, OpenBLAS's
      optimised ARM64 kernels return wrong matrix products (pymatgen's supercell construction
      fails, without our module loaded); with OPENBLAS_CORETYPE=ARMV8 everything is correct, so
      the two Python suites were run that way. Found on the way: CaDiCaL's build needs `make`
      even under Ninja; CMake now checks for it up front and the README lists it.
      GitHub CI (2026-11-28, github.com/xtroyjx-ai/mat-sat-cas): all four jobs pass on real
      hardware, including macOS ARM64 (AppleClang 21, Homebrew Boost 1.92): 7/7 suites, the
      interval suite included, so Apple's libm stays within kTranscUlps. Found on the way: the
      macos-14 runner image is retired (now macos-latest), and Boost >= ~1.87 needs C++14, so the
      bundled SymEngine is now built with -std=c++14 (it forced C++11)

## Phase 2 — Python layer
- [x] 7. nanobind bindings (`-DMAT_SAT_CAS_BUILD_PYTHON=ON -DPython_EXECUTABLE=~/.venv/bin/python`),
      staged at `build/rel/python` (use `PYTHONPATH=build/rel/python`, venv untouched); oracle
      exceptions caught in the engine and rethrown from `solve()`
- [x] 8. Duplicate periodic-image edges deduplicated in the engine; `topology_from_pymatgen` keeps
      self-image bonds, checks label count, cutoff and sublattice names, snaps 1.0 -> 0.0 (audit S-07)
- [x] 9. `tests/test_python_api.py` (ctest `python_api`)

## Phase 3 — BiFeO3 spin-stiffness example (`examples/bfo_spiral_wave.py`)
- [x] 10. Runs end-to-end; small fixes from review
- [x] 11. DECISION -> 4x2x2 cell (16 sites). On 2x2x2, 4 d0 ions force 4 Ni2+ and no Fe3+, which
      the mean-spin gate prunes, so Mode A could never fire. Full enumeration now: 11,514 verified
      crystals, Mode A fires 559 times
- [x] 12. DECISION -> variational stiffness bound as an interval gate (Gate 4). Proven upper bound
      rho^(a)/rho_bulk <= mean v(s)/W_FeFe; `check_model_preconditions()` raises ValueError if any
      assumption fails. Same 11,514 results with and without it; oracle calls 161,778 -> 128,950
      (-20%), 40 s -> 36 s. The bound is loose: the Python oracle now dominates full enumeration
- [x] 12b. Audit M-07: explicit ValueError checks instead of assert, Mode A blocks the full
      assignment if no d0 site exists, Laplacian zero-mode threshold relative to the spectrum

## Phase 4 — Performance
- [x] 13. Profiled (see 14 for the follow-ups it motivated)
- [x] 14(a). Rounding mode set once per evaluation (= item 2a)
- [x] 14(b). Incremental lex-leader scan: per-permutation resume position and satisfied set,
      undone on backtrack; full scan kept for complete models. Burnside 4x4x4: 45-60 s -> 25 s
- [x] 14(c). Watched-site lex scanning: a permutation is rescanned only when a site at its
      frontier changes (full rescan once after each backtrack). Burnside 4x4x4 27.8 s -> 18.6 s,
      4x4x4 re-verify 2.2 s -> 1.4 s
- [x] 14(d). Native C++ `HelicityStiffnessOracle` (`add_helicity_stiffness_oracle`, grounded
      Cholesky per component; matches the Python oracle to 1e-15) plus a partial-assignment
      checker: once the strain knob is fixed, filling undecided sites with Fe gives the stiffest
      possible completion, so if that is too soft the subtree is pruned. 4x2x2 full enumeration:
      Python oracle 35.8 s -> native 20.9 s -> native + partial pruning 14.9 s; oracle calls
      128,950 -> 11,514 (every call is now an acceptance). Tested in `tests/test_stiffness_oracle.py`
- [x] 14(e). Hot-loop buffers reused (`build_cache_into`, core extraction); small gain. Python
      oracles already get the topology by reference. Found and fixed: an engine whose Python
      oracle reaches the engine again leaked (cycle through C++ invisible to the GC); the binding
      now implements tp_traverse / tp_clear
- [x] 14(f). `set_time_limit()`, `set_conflict_limit()`, `last_solve_budget_exhausted()`

## Phase 5 — Physics realism audit (literature review supplied 2026-11-26)
- [x] 15. Hamiltonian convention fixed: classical S, bonds counted once, |J1(Fe-Fe)| = 5.30 meV
      (Fishman 2017; was 4.50 meV mixing conventions, -15% on W(Fe-Fe)). The three literature
      conventions reproduce the same ~73 meV magnon bandwidth. J2, DMI, anisotropy omitted with
      reasons. Ledger: `docs/physics_dossier.yaml`. Effect: 4x2x2 now has 10,393 solutions (was 11,514)
- [x] 16-pre. Couplings raised from placeholders (2.2, 1.5 meV) to superexchange ESTIMATES (2026-11-28):
      J(Ni-Ni) = 19 meV (NiO's 19.0 meV scaled for BiFeO3's bond angle and length, range 15-23),
      J(Fe-Ni) = 9.5 meV (geometric mean of the sigma-path bond energies), about +-30%. Derivation
      and a full-enumeration sweep in the dossier: 10,393 -> 179,416 crystals (130k-272k across
      the range), so DFT still matters. The 4x2x2 oracle comparison
      in test_stiffness_oracle and benchmarks/constrained_bfo.py pin the old placeholders
- [ ] 16. Protocol written for the cluster run (2026-11-28): `docs/dft_protocol.md`, cells generated
      and checked by `dft/make_cells.py` (charge balance, G-type / AF2 order, bonds per pair).
      J1(Fe-Ni), J1(Ni-Ni) remain ESTIMATES until DFT+U: four-state (Song et al. 2019), or one
      TB2J magnetic-force-theorem run (SIESTA, MACE/CHGNet-relaxed cell) for all three, in
      relaxed, charge-balanced R3c cells (e.g. Bi8Fe6NiTiO24, Bi8Fe4Ni2Ti2O24; never uncompensated
      Bi8Fe7NiO24) plus competing-phase / energy-above-hull checks. Expectation recorded in the
      dossier: Fe-Ni AFM (half-filled eg on both ions).
      The real risk is Ni-Ni outweighing Fe-Ni: dominance needs J1(Fe-Ni) >= 0.4 J1(Ni-Ni)
      Method checked against the Song et al. PDF (2026-11-27; four_state_method in the dossier):
      for Fe-Ni divide by 4 S_Fe S_Ni = 10, not Eq. 7's 4 S^2, or J(Fe-Ni) is off by 2.5x.
      `four_state_exchange()` in the example does this: feed it the four energies (in meV)
- [x] 16a. DECIDED: keep the ValueError when Fe dominance fails (no speculative fallback).
      SUPERSEDED 2026-11-28 (requested): any non-negative couplings now run, with exact answers.
      The oracle's stiffest completion gives every bond touching an open site its largest possible
      weight, and clauses leave out only sites on a maximal species (at least as strong as every
      species against every partner), so no species needs to dominate; the variational gate gets
      v from variational_weights(), valid for any W. Same results while Fe dominates (179,416);
      tested by lemma fuzzing and a bound check on three formerly refused coupling sets, and by 3
      new mutants (all killed)
- [x] 17a. Documented: min_rho_rel reframed as an AFM-order margin, not cycloid unwinding (Gross
      et al. 2017 see an intact cycloid at ~0.4% compressive strain); Bi3+ CN8 radius makes the
      Goldschmidt gate a bulk-relative window; pseudo-cubic cell flagged as a centrosymmetric
      surrogate; test_equivalence's 1.38 A marked as a synthetic constant
- [ ] 17b. DEFERRED (decided): stay on the pseudo-cubic 4x2x2 cell until the model gains a polar
      term (e.g. DFT short- vs long-Bi-Fe-site preference, DMI). With only inversion-invariant
      constraints, R3c would just split each non-centrosymmetric motif into two twins with identical
      physics and double the enumeration. When it is done:
        * fixed one-species Bi and O sublattices make spglib see R3c (verified in
          test_python_api: R3c with Bi/O, R-3m for Fe alone); they cost no branching
        * project bond_delta onto Cartesian pseudo-cubic axes (x_pc, y_pc, z_pc), which the R3c
          3-fold rotation and glides permute, keeping min over axes of rho_rel R3c-invariant
        * Gate 4 does not need axis-parallel bonds: the bound holds whenever every site has the
          same sum over its bonds of (Delta_e . u)^2 for each twist axis u (true for the Fe
          rhombohedral Bravais lattice: six neighbours +-d1, +-d2, +-d3 at every site), so relax
          check_model_preconditions() from "two bonds per site and axis" to that condition
        * verify twist-axis symmetry with enable_oracle_symmetry_audit() (it now covers partial
          checkers too) on a small cell before relying on partial pruning

## Packaging
- [x] `pyproject.toml` (scikit-build-core): `pip install .` builds SymEngine (new CMake fallback),
      spglib, CaDiCaL and nanobind from pinned commits and links them statically; verified in a
      fresh venv (wheel = package + one extension, only system libc/libstdc++ dependencies).
      README.md documents prerequisites (C++20 compiler, CMake >= 3.25, Boost headers, git)
- [x] `solution_to_pymatgen()` / `solution_to_cif()`; the example's `--cif-dir` writes complete
      perovskites (B sites + fixed Bi3+ / O2-), knobs and gate values as CIF comments
- [x] Licence: LGPL-3.0-or-later (`COPYING.LESSER` + the GPL-3.0 text in `COPYING`, as the
      LGPL requires). Users may import mat-sat-cas from code under any licence; modified versions
      of mat-sat-cas itself must stay LGPL. `THIRD_PARTY_LICENSES` carries the notices of the
      statically linked SymEngine (+ Teuchos, cereal), spglib, CaDiCaL, nanobind (+ robin-map) and
      Boost, all permissive and LGPL-compatible. All three files ship in the wheel
      (`License-Expression: LGPL-3.0-or-later`, PEP 639 metadata)
- [x] Copyright holder: Troy Jacobs (sole author). README licence section, `authors` in
      pyproject.toml, and an SPDX licence + copyright header on every project source file
- [ ] Optional: CI building wheels (cibuildwheel) so users need no compiler

## Verification status
- [x] `ctest`: 7 suites pass (~60 s; `ctest -j4` runs them in parallel)
- [x] `python3 tests/mutation_check.py`: all 61 mutants killed (~9 min, parallel isolated worker
      trees under `build/rel/mutation_workers/`; your sources are never modified). Four equivalent
      mutants are documented as deliberately excluded

## Done earlier
- [x] Review catches #1-#5, build fixes (CaDiCaL 2.1.3, SymEngine exp, abs Jacobian)
- [x] Build hygiene (audit S-05): dependencies pinned to commit SHAs, -O level from
      CMAKE_BUILD_TYPE (default Release), -march=native opt-in (`MAT_SAT_CAS_NATIVE`), rounding flags
      PUBLIC on the core target, CaDiCaL built with all cores and CMAKE_CXX_FLAGS
