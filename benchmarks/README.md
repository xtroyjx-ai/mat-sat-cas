# Benchmarks: mat-sat-cas vs enumlib and supercell (2026-11-27)

**Summary.**
- *Correctness:* all three tools give identical counts on every case they complete (11 cases:
  cubic, ternary, multi-sublattice with vacancies, and non-orthogonal polar R3c).
- *Plain enumeration* (list every symmetry-distinct arrangement): mat-sat-cas is usually the
  slowest of the three. enumlib or supercell wins depending on the case.
- *Constrained search*, what mat-sat-cas is built for: on the BiFeO3 example it is at least 2.4x
  faster than the best enumerate-then-filter pipeline. It reaches the same answer while
  enumerating none of the 2.77 million arrangements that pipeline has to go through.

## Setup

| | |
|---|---|
| Machine | AMD Ryzen 7 3700X (8 cores / 16 threads), Debian 13, single-threaded runs |
| mat-sat-cas | this repository, Release build (GCC 14.2) |
| enumlib | github.com/msg-byu/enumlib commit 27c18dc (symlib v2.0.2), gfortran 14.2 `-O3` |
| supercell | v2.1.2 official Linux binary (Okhotnikov, Charpentier & Cadars, J. Cheminform. 8, 17 (2016)) |

The question asked of all three tools is the same. Take one fixed supercell of a parent structure
and a fixed number of each species on each sublattice. How many configurations are distinct
under the parent's space group restricted to that supercell?

How each tool was set up:
- **enumlib** runs in its fixed-cell mode, which, like the other two, keeps configurations that
  repeat with a smaller period.
- **supercell** gets a CIF with the full space-group operations. With a P1 CIF it silently uses
  far fewer operations and over-counts. It runs with `-n r1`, which enumerates and merges
  everything but writes a single CIF, so file output does not dominate its time.
- **Times** are wall-clock and include each tool's input parsing and symmetry analysis.

## 1. Plain enumeration (`compare_enumerators.py`)

| Case (perovskite unless noted) | Distinct | mat-sat-cas | enumlib | supercell |
|---|---:|---:|---:|---:|
| B 2x2x2, Fe4/Ti4 | 6 | 0.02 s | 0.00 s | 0.20 s |
| B 3x3x3, Fe18/Ti9 | 4,023 | 4.3 s | 10.1 s | **4.0 s** |
| B 4x4x4, Fe60/Ti4 | 432 | 17.2 s | **3.0 s** | 76.4 s |
| B 4x4x4, Fe58/Ti6 | 29,187 | 544 s | 267 s | **80 s** |
| B 4x4x4, Fe60/Ti2/Mg2 | 2,047 | 35.0 s | **18.3 s** | 77.9 s |
| B 4x2x2, Fe8/Ti4/Mg4 | 14,947 | 5.3 s | 3.8 s | **0.4 s** |
| A+B 2x2x2, Sr4/La4 + Fe4/Ti4 | 52 | **0.02 s** | 0.17 s | 0.21 s |
| A+B+O 2x2x2, Sr4/La4 + Fe6/Ti2 + O22/Vac2 | 1,908 | 0.76 s | crashes | **0.31 s** |
| A+B+O 2x2x2, Sr6/La2 + Fe4/Ti4 + O21/Vac3 | 12,406 | 5.9 s | crashes | **0.34 s** |
| R3c BiFeO3 hex 2x2x1, Fe20/Ti4 (Bi, O fixed) | 162 | 0.23 s | **0.02 s** | 0.67 s |
| R3c BiFeO3 hex 2x2x1, Fe18/Ti6 (Bi, O fixed) | 1,920 | 1.5 s | **0.24 s** | 0.67 s |

**enumlib crashes** on the three-sublattice vacancy cases, with a segmentation fault (in a
bounds-checked build: "index above upper bound" in `labeling_related.f90`). Its
fixed-concentration algorithm sizes a table by the number of labellings of all sites with all
labels, and with six labels on 40 sites that number overflows.

**Why mat-sat-cas is slow here.** It finds each arrangement as a separate SAT solution and checks
lex-leader symmetry against every group operation (3,072 for 4x4x4). The other two tools are
specialised enumeration algorithms. When every arrangement is wanted, use one of them.

## 2. Constrained search (`constrained_bfo.py`)

The problem is the BiFeO3 example (`python/mat_sat_cas/examples/bfo_spiral_wave.py`):
- 16 B sites, each Fe/Ni/Ti/Zr, plus a 3-state strain knob;
- charge neutrality;
- tolerance-factor, magnetic-fraction and mean-spin limits;
- no Zr-Zr neighbours;
- a minimum spin stiffness computed on the bond graph.

The benchmark uses the example's couplings as of 2026-11-27 (J(Fe-Ni) = 2.2, J(Ni-Ni) = 1.5 meV,
pinned in `constrained_bfo.py`). The example has since moved to estimates that let about 17x more
crystals through, which makes both routes slower but leaves the comparison's logic unchanged.

It was solved two ways:

1. **mat-sat-cas, constraints inside the search:** 10,393 crystals in **13.0 s**.
2. **Enumerate, then filter**, with every advantage given to this route:
   - the composition-only constraints are applied first, which costs nothing: 25 compositions
     survive;
   - every distinct arrangement of those 25 compositions is enumerated: **2,765,216**;
   - each one is filtered by the Zr-Zr rule and the native C++ stiffness code: 16.2 s.

   The result is **the same 10,393 crystals**, an independent check of all of route 1's pruning.

| Enumerator in route 2 | Enumeration | + filtering | Total |
|---|---:|---:|---:|
| enumlib | 15.4 s | 16.2 s | **at least 31.6 s**, plus converting 2.77 M labellings to site positions (not measured) |
| mat-sat-cas used as a plain enumerator | 2,349 s | 16.2 s | 2,365 s |

So constrained search wins by at least 2.4x against enumlib, the faster enumerator here. That
figure is a floor: the enumlib route would also need its labellings mapped to positions before
any physics can run on them. The margin depends on how tight the constraints are. Here only
0.38% of the enumerated arrangements survive. The tighter the constraints and the larger the
cell, the more enumerate-then-filter wastes; with loose constraints, a fast enumerator plus a
cheap filter would win.

The per-composition arrangement counts from enumlib were checked against Burnside's lemma over
the engine's 64-element group. 24 of 25 agree. The exception is the all-Fe composition (exactly
1 arrangement), where enumlib reports "No structures were generated", an edge case with a single
label.

## What mat-sat-cas does that enumlib and supercell do not

- Charge neutrality with variable composition, as one search, instead of one run per composition.
- Neighbour rules, non-linear property gates with sound interval arithmetic, and user oracles
  whose rejections are learned as clauses that prune every similar arrangement.
- Non-spatial design choices (e.g. a strain state) searched together with the arrangement.

What they do that mat-sat-cas does not:
- enumlib enumerates over all supercell shapes of a given size (derivative structures).
- Both are much faster when every arrangement is wanted.
- supercell also computes Coulomb energies for ranking structures.

## Reproducing

```bash
python benchmarks/compare_enumerators.py --enum /path/to/enum.x --supercell /path/to/supercell
python benchmarks/constrained_bfo.py --enum /path/to/enum.x
```

Build enumlib with optimisation: pass the same `FFLAGS="-O3 -fPIC -ffree-line-length-none
-fno-underscoring -I../symlib/src"` to `make` in `src/`, so that `symlib` is not rebuilt with its
default debug flags. Build serially, because parallel builds race on Fortran module files.
