# BiFeO3 example: status (2026-11-27)

`python/mat_sat_cas/examples/bfo_spiral_wave.py` uses mat-sat-cas to enumerate co-doped BiFeO3
crystals: Fe3+ sites partly replaced by Ni2+ and the non-magnetic Ti4+ / Zr4+, filtered by
charge neutrality, a tolerance-factor window, magnetic dilution limits and a spin-stiffness
requirement. **It is a working demonstration of the engine, not a materials prediction.** Two of
its magnetic couplings and its stiffness thresholds are placeholders, and the crystal geometry
is simplified (details below). Every numerical parameter and its source is listed in
[`physics_dossier.yaml`](physics_dossier.yaml).

```bash
python -m mat_sat_cas.examples.bfo_spiral_wave --max-solutions 20 --cif-dir motifs/
```

## At a glance

| Part | Status |
|---|---|
| Search: charge, gates, symmetry, stiffness oracle | Done, tested against brute force and independent symmetry counts |
| Fe-Fe coupling, J1 = 5.30 meV | From literature (Fishman 2017); cross-checked against two neutron studies |
| Ionic radii | From literature (Shannon 1976) |
| Fe-Ni and Ni-Ni couplings (2.20, 1.50 meV) | **Placeholders**, need DFT+U calculations |
| Stiffness thresholds per strain state | **Placeholders** |
| Crystal geometry | **Simplified**: pseudo-cubic cell, not the real polar R3c structure |
| Thermodynamic stability of the doped crystals | **Not checked** |

## The model

- **Cell:** 4x2x2 pseudo-cubic B-site supercell (16 Fe/Ni/Ti/Zr sites, a_pc = 3.96 A). Bi
  (16 Bi3+) and O (48 O2-) are fixed, not searched; they are added back when exporting CIF files.
  spglib sees R-3m (64 operations), because the B sublattice alone is centrosymmetric.
- **Strain knob:** one of three states (bulk, 0.5% compressive, 0.5% tensile), each with its own
  stiffness requirement and tolerance-factor shift.
- **Constraints:**
  - charge neutrality;
  - no Zr4+ next to Zr4+;
  - Goldschmidt tolerance factor within a window relative to bulk (bulk t = 0.8886, with the
    Bi3+ CN8 radius because Shannon gives no CN12 value);
  - at least 62.5% magnetic sites;
  - mean spin at least 1.
- **Spin stiffness:** classical Heisenberg antiferromagnet, H = sum over bonds of |J_ab| S_a.S_b,
  spins S(Fe3+) = 5/2, S(Ni2+) = 1, Ti4+ and Zr4+ non-magnetic. The stiffness along each axis is
  computed exactly on the bond graph and must reach the strain state's requirement relative to
  undoped BiFeO3. A proven upper bound on the stiffness prunes too-soft compositions early, and a
  native C++ checker prunes partial assignments.
- **Left out on purpose** (reasons in the dossier):
  - next-nearest-neighbour exchange (~7.5% effect on stiffness), because it breaks the
    monotonicity the pruning relies on;
  - Dzyaloshinskii-Moriya interaction and single-ion anisotropy, which set the cycloid, not the
    exchange stiffness.

## Current results

A full enumeration takes about 15 s and returns **10,393 symmetry-distinct crystals**. Every one
was checked by the stiffness calculation, and 103,988 partial assignments were ruled out early.

| | |
|---|---|
| By strain state | bulk 9,322, tensile 1,054, compressive 17 |
| Compositions | 14 distinct; most have 10 Fe, 3 Ni, 3 Ti/Zr (8,793), then 12 Fe, 2 Ni, 2 Ti/Zr (1,520) |

These numbers depend directly on the placeholder couplings and thresholds, so they say how the
search behaves, not which crystals are good.

## What has been verified

- The engine's results equal brute-force enumeration on small cells. That includes vacancies on
  three sublattices at once and up to 64 species per site.
- Symmetry handling matches independently built groups and Burnside counts on cubic, 120-degree
  hexagonal and polar R3c cells.
- The native stiffness oracle matches the reference Python implementation to 1e-15 on 3,000
  random assignments.
- Mutation testing: 58 deliberately planted bugs, all caught by the test suites.
- The literature values were checked against the PDFs in `Journal References/`, with one
  correction found. The four-state formula as printed in Song et al. (2019, Eq. 7) holds only for
  equal spins; for an Fe-Ni pair the divisor is 4 S_Fe S_Ni = 10. `four_state_exchange()` in the
  example applies the right divisor automatically.

## What would turn this into a prediction

In order of importance:

1. **Fe-Ni and Ni-Ni couplings from DFT+U** (four-state method).
   - **Cells:** relaxed, charge-balanced R3c supercells such as Bi8Fe6NiTiO24 and
     Bi8Fe4Ni2Ti2O24. Never use Bi8Fe7NiO24 without a co-dopant: it creates a spurious hole and
     misleading ferrimagnetism.
   - **Expectation:** Fe-Ni antiferromagnetic. Ni-Ni probably 8-15 meV (NiO: 19 meV), well above
     the 1.5 meV placeholder.
   - **Risk:** the stiffness pruning requires Fe to stay the strongest coupling partner,
     J(Fe-Ni) >= 0.4 J(Ni-Ni). If real values break that, the example stops with an error by
     design rather than solving a wrong model.
   - **Effort:** several days of computing on a desktop, or hours on a cluster. Not started (decided
     2026-11-27).
2. **Stability check:** energy above the convex hull against competing phases (Bi2Fe4O9,
   NiFe2O4, NiO, Bi4Ti3O12, ZrO2, TiO2), and whether Ni stays 2+ and Fe 3+.
3. **Stiffness thresholds** grounded in data, e.g. how much dilution long-range antiferromagnetic
   order survives (bulk T_N ~ 640-650 K). The current values are not a cycloid-unwinding
   criterion: Gross et al. (2017) image an intact cycloid at ~0.4% compressive strain, where
   strain acts through anisotropy, which this model omits.
4. **Real R3c geometry,** deferred until the model has a polar term. With only inversion-symmetric
   constraints, R3c would only split each crystal into two mirror twins with identical physics.
   The steps for switching are listed in `TODO.md` (item 17b).

## Files

| File | Contents |
|---|---|
| `python/mat_sat_cas/examples/bfo_spiral_wave.py` | The example and its parameters |
| `docs/physics_dossier.yaml` | Every parameter with source, status and caveats |
| `TODO.md`, phases 3 and 5 | Decisions taken and open items (15-17b) |
| `tests/test_stiffness_oracle.py` | Stiffness oracle and four-state formula tests |
| `Journal References/` (not shipped with the package) | Source papers |
