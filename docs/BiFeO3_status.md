# BiFeO3 example: status (2026-11-28)

`python/mat_sat_cas/examples/bfo_spiral_wave.py` uses mat-sat-cas to enumerate co-doped BiFeO3
crystals: Fe3+ sites partly replaced by Ni2+ and the non-magnetic Ti4+ / Zr4+, filtered by
charge neutrality, a tolerance-factor window, magnetic dilution limits and a spin-stiffness
requirement. **It is a working demonstration of the engine, not a materials prediction.** Two of
its magnetic couplings are estimates rather than calculations, its stiffness thresholds are
placeholders, and the crystal geometry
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
| Fe-Ni and Ni-Ni couplings (9.5, 19 meV) | **Estimates** (superexchange scaling from NiO and BiFeO3 data, about +-30%); DFT+U still needed |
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

A full enumeration takes about 3 minutes and returns **179,416 symmetry-distinct crystals**.
Every one was checked by the stiffness calculation, and 425,511 partial assignments were ruled out
early.

| | |
|---|---|
| By strain state | bulk 147,817, tensile 30,565, compressive 1,034 |
| Compositions | 18 distinct; mostly 8 Fe, 4 Ni, 4 Ti/Zr (87,000), then 6 Fe, 5 Ni, 5 Ti/Zr |
| By Ni count | 0: 3, 1: 48, 2: 2,465, 3: 30,921, 4: 110,990, 5: 34,989 |

With the earlier placeholder couplings (2.2 and 1.5 meV) the same search gave 10,393 crystals,
all of which are still in this set. The count is sensitive to J(Ni-Ni): across its estimated range
(15-23 meV) it runs from 130,000 to 272,000 (sweep in the dossier). Together with the placeholder
stiffness thresholds, that makes these numbers a statement about how the search behaves, not about
which crystals are good.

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
   - **Expectation:** Fe-Ni antiferromagnetic. The current estimates are J(Fe-Ni) ~ 9.5 meV and
     J(Ni-Ni) ~ 19 meV (15-23), about +-30%.
   - **Risk:** the stiffness pruning requires Fe to stay the strongest coupling partner,
     J(Fe-Ni) >= 0.4 J(Ni-Ni), and the stiffness bound needs W(Fe,Ni) <= (W(Fe,Fe) + W(Ni,Ni)) / 2.
     A J(Fe-Ni) 30% off the estimate in either direction breaks one of them; the example then
     stops with an error by design rather than solving a wrong model.
   - **Cheaper route:** TB2J (magnetic force theorem) gets all three couplings from one DFT run of
     a cell containing Fe-Fe, Fe-Ni and Ni-Ni pairs, e.g. with SIESTA, after relaxing the cell with
     a machine-learned potential (MACE-MP-0 or CHGNet). Its sign and double-counting conventions
     differ from this model's and must be converted.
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
