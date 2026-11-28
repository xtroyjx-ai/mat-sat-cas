# DFT protocol: Fe-Ni and Ni-Ni exchange couplings in BiFeO3

These instructions are for whoever runs the calculations. The goal is three nearest-neighbour
exchange couplings in co-doped R3c BiFeO3: Fe-Fe (as a check), Fe-Ni and Ni-Ni. They replace the
estimates the mat-sat-cas BiFeO3 example uses now (see `docs/physics_dossier.yaml`).

The recommended route is one DFT+U run per cell, read with TB2J's magnetic force theorem. The
four-state total-energy method (section 6) works too, with more runs. Everything marked
**Required** is about what we need back and how to count it. Everything else is a starting value
you should adjust to your codes and convergence tests.

## 1. What we need back

For each nearest-neighbour bond between magnetic ions, the **bond energy W in meV**, defined by

> E = sum over bonds, each bond counted once, of W_ab (e_a . e_b)

where e_a, e_b are unit vectors along the moments. W > 0 means antiferromagnetic. **(Required)**
This convention doesn't depend on spin length, so it sidesteps the usual S versus sqrt(S(S+1))
ambiguity. We convert to our J ourselves (J = W / (S_a S_b) with S(Fe3+) = 5/2, S(Ni2+) = 1).

Please send:

| Item | Detail |
|---|---|
| W for every Fe-Fe, Fe-Ni and Ni-Ni nearest-neighbour bond | Per bond (site indices from `manifest.json`, lattice image, length), plus the raw TB2J value |
| The same for the second-neighbour bonds | Optional, for the record |
| Atomic moments per site | Mulliken or similar; see the checks in section 5 |
| Band gap of each cell | Must be insulating |
| U values, functional, basis or pseudopotentials, k-mesh, cutoff | Everything needed to reproduce |
| Total energies | Every run, in eV |
| Relaxed structures | CIF |
| Raw outputs | `TB2J_results/` folders and the DFT output files |

## 2. Cells

`python dft/make_cells.py --out cells/` (needs pymatgen) generates all of them. It also checks charge
balance and the magnetic order before writing anything. Each cell gets a CIF, a POSCAR
(`.vasp`), a SIESTA geometry block with initial moments (`_geometry.fdf`), and an entry in
`manifest.json`. The manifest records each magnetic site's species, intended spin and position,
and every nearest-neighbour pair with **how many periodic bonds join it**.

| Cell | Composition | Atoms | Purpose |
|---|---|---:|---|
| `nio_af2` | NiO, AF2 order | 4 | Calibrate U(Ni) against NiO's measured 180 deg coupling |
| `bfo_prim` | BiFeO3 R3c primitive, G-type | 10 | Calibrate U(Fe) against BiFeO3's known coupling |
| `bfo_prim_fm` | the same, ferromagnetic | 10 | Total-energy cross-check of sign and scale |
| `bfo_pc_undoped` | Bi8Fe8O24, G-type | 40 | Reference for the doped cells |
| `bfo_pc_feni` | Bi8Fe6NiTiO24 | 40 | **Fe-Ni**: Ni with only Fe neighbours, Ti on the far site |
| `bfo_pc_nini` | Bi8Fe4Ni2Ti2O24 | 40 | **Ni-Ni**: an adjacent Ni pair, plus more Fe-Ni bonds |
| `bfo_pc_feni_tinn` | Bi8Fe6NiTiO24, Ti next to Ni | 40 | How much J(Fe-Ni) depends on the local environment |

Constraints on the cells:
- **Structure:** R3c BiFeO3 from Kubel & Schmid (1990). The 40-atom cells are the 2x2x2
  pseudocubic supercell (a = 7.93 A, alpha = 89.43 deg).
- **Charge balance (Required):** every Ni2+ comes with a Ti4+. Do not use Bi8Fe7NiO24 without a
  co-dopant. An uncompensated Ni creates a hole (Ni3+, Fe4+ or on oxygen), and it gives a
  half-metallic, ferrimagnetic state that the solver never sees.
- **Magnetic order:** G-type antiferromagnetic (every magnetic ion antiparallel to its six
  neighbours), with Ti non-magnetic. Collinear, no spin-orbit coupling.
- **Relaxation:** the positions in the files are those of undoped BiFeO3, so relax the doped
  cells before the final runs (section 4).

## 3. Calibration (do this first)

The couplings depend strongly on U, so U is fixed against two measured couplings and then kept
the same in every production run.

1. **U(Ni), from NiO `nio_af2`.** Try U_eff(Ni) = 5, 6, 7 eV. The target is the 180 deg
   Ni-O-Ni bond, which has 6 periodic bonds in this cell. It should give **W = 19.0 meV**
   (inelastic neutron scattering, Hutchings & Samuelsen 1972; S = 1, so W = J). Pick the U
   closest to it.
2. **U(Fe), from BiFeO3 `bfo_prim`.** Try U_eff(Fe) = 3, 4, 5 eV.
   - Target: the nearest-neighbour Fe-Fe bond should give **W = 33 meV**. That is Fishman's
     J1 = 5.30 meV x (5/2)^2.
   - Spread: other published fits correspond to 27-38 meV, so anything in that range is
     defensible.
   - Choice: pick the U closest to 33 meV and report all three values.
3. **Cross-check the sign and scale with total energies, `bfo_prim` vs `bfo_prim_fm`.**
   - In the primitive cell each Fe has its six neighbours on the other Fe's images, so there are
     6 nearest-neighbour bonds.
   - Going from G-type to ferromagnetic flips all of them, while second neighbours stay parallel
     in both. So **E_FM - E_G = 12 W**, plus small third-neighbour terms. Expect about 0.4 eV per
     cell.
   - Compare this W with TB2J's from step 2. They should agree within about 20% (the force theorem
     and total-energy differences are not identical). A factor of 2, or a sign, means the TB2J
     convention below was misread.

**TB2J convention.** TB2J writes its isotropic exchange as E = -sum over i != j of J_ij e_i.e_j.
That sum counts each pair twice and calls a negative J antiferromagnetic, so **W = -2 J_TB2J**.
Check this against the documentation of the TB2J version you use; step 3 exists to catch a
mistake here.

## 4. Production runs

With the calibrated U values, for `bfo_pc_undoped`, `bfo_pc_feni`, `bfo_pc_nini` and
`bfo_pc_feni_tinn`:

1. **Relax** the ionic positions at fixed cell in DFT+U, starting from the G-type moments in the
   geometry file. Use a force tolerance of 0.02 eV/A. Keeping the cell fixed is fine at this
   dopant concentration. If you also relax `bfo_pc_undoped`'s cell, report how far it moves.
2. **Single point** on the relaxed geometry, keeping the Hamiltonian for TB2J (SIESTA:
   `SaveHS true`).
3. **TB2J:** `siesta2J.py --fdf_fname <cell>.fdf --elements Fe Ni --kmesh 7 7 7`. Increase the
   k-mesh until the nearest-neighbour values change by less than 0.2 meV.
4. **Read off W** (= -2 J_TB2J) for each nearest-neighbour bond.
   - The manifest's `nn_pairs` lists them. In these cells each pair is joined by 2 periodic bonds,
     which TB2J reports separately; give both, they should be close.
   - Fe-Fe bonds far from the dopants should come out within about 10% of `bfo_pc_undoped`'s.

`dft/siesta_template.fdf` and `dft/job_siesta.slurm` are starting inputs for SIESTA. Their
DFT+U block must be written for your SIESTA version. Another code TB2J supports (OpenMX, ABACUS,
or any code through Wannier90) is equally fine, with the same cells and checks.

Starting settings (converge them):
- **Functional:** PBEsol + U (Dudarev U_eff on Fe 3d and Ni 3d, none on Ti or Bi).
- **Pseudopotentials:** PseudoDojo with semicore states (Bi 5d, Fe/Ni/Ti 3s3p).
- **Basis:** DZP.
- **Mesh cutoff:** 400 Ry.
- **k-mesh:** 4x4x4 for the 40-atom cells, 6x6x6 for the primitive, 8x8x8 for NiO AF2.

## 5. Checks before trusting a result

| Check | Expected | If not |
|---|---|---|
| Fe moment | about 4.0-4.3 mu_B | Not Fe3+ high spin |
| Ni moment | about 1.5-1.8 mu_B | Below about 1.3 suggests Ni3+ or a hole: charge balance failed |
| Ti moment | below about 0.2 mu_B | Ti is not 4+ |
| Band gap | above about 1 eV | Metallic: wrong state, results unusable |
| Spin signs | match `initial_moment_muB` in the manifest (G-type) | The run converged to another magnetic state; restart with stronger initial moments |
| Calibration | W(Fe-Fe) 27-38 meV, W(Ni-Ni, NiO) about 19 meV | Revisit U |

## 6. Alternative: four-state total energies

If TB2J is not an option, for each target pair (i, j) in a relaxed production cell:
1. **Four single points:** i and j both up, both down, and each way antiparallel, with every
   other moment as in the G-type background.
2. **Combine:** with ΔE = E_uu + E_dd - E_ud - E_du, each periodic bond between i and j has
   **W = ΔE / (4 n_bonds)**.
   - n_bonds is listed in the manifest: 2 for nearest-neighbour pairs in the 40-atom cells, 6 in
     the 10-atom primitive cell.
   - Leaving it out is the usual factor-of-2 (or factor-of-6) error.
   - `four_state_exchange(..., n_bonds=...)` in `python/mat_sat_cas/examples/bfo_spiral_wave.py`
     does this conversion.
3. **Pairs needed:** Fe-Fe in `bfo_pc_undoped`, Fe-Ni in `bfo_pc_feni`, and Ni-Ni plus Fe-Ni in
   `bfo_pc_nini`.

That is 12-16 single points instead of 4, all on the same relaxed geometries.

## 7. Cost estimate

For one node of about 32 cores, SIESTA:

| Step | Runs | Size | Rough time each |
|---|---:|---:|---|
| NiO calibration | 3 | 4 atoms | minutes |
| BiFeO3 calibration, plus FM cross-check | 4 | 10 atoms | under 1 hour |
| Relaxations | 4 | 40 atoms | 6-24 hours |
| Single points + TB2J | 4 | 40 atoms | 1-4 hours |

That's roughly 1-4 node-days in total. Magnetic DFT+U with Fe and Ni can converge to the wrong
state or not at all; the checks in section 5 catch the first, and the second costs time.

## 8. What happens with the results

We take the nearest-neighbour W values and the spread across bonds and cells, convert them to J,
put them in the example's `J_MATRIX` with provenance in the dossier, and rerun the enumeration.
The engine accepts any non-negative couplings, so whatever the calculation finds can be used
directly.
