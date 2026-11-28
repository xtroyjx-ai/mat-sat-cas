# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""
Doped BiFeO3 Spin-Wave Connectivity & Stiffness Demo (mat-sat-cas).

MODEL PROVENANCE (read before interpreting outputs physically; full ledger with sources in
docs/physics_dossier.yaml):
  - HAMILTONIAN CONVENTION: H = sum over undirected nearest-neighbour bonds, each counted once, of
    |J_ab| S_a . S_b with CLASSICAL spin lengths (Fe3+ HS = 5/2, Ni2+ = 1, Ti4+ = Zr4+ = 0, d0).
    Literature J values are only comparable within one convention: Jeong et al. (2012) quote
    J = 4.38 meV with sqrt(S(S+1)), Matsuda et al. (2012) J1 = 6.48 meV with a 200 K moment; all
    three reproduce the ~73 meV magnon bandwidth. Pair weight W_ab = |J_ab| S_a S_b.
  - LITERATURE CONSTANTS:
      * |J1(Fe-Fe)| = 5.30 meV, classical S = 5/2 (Fishman 2017, Table 2). Omitted: frustrating
        next-nearest J2 = 0.2 meV (would add negative Laplacian weights and break the monotonicity
        the conflict clauses rely on), DMI and single-ion anisotropy (they set the cycloid, not
        exchange stiffness).
      * Ionic radii (Angstroms), Shannon (1976): O2- (VI) 1.40, Fe3+ (VI, HS d5) 0.645,
        Ti4+ (VI) 0.605, Ni2+ (VI) 0.690, Zr4+ (VI) 0.720, Bi3+ (VIII) 1.17. Shannon has no CN12
        Bi3+ radius (and notes the 6s2 lone pair makes BiFeO3's cell larger than LaFeO3's), so the
        CN8 value gives bulk t = 0.8886 and the Goldschmidt gate is a window RELATIVE to bulk
        (t >= 0.878, i.e. Delta t >= -0.011), not an absolute perovskite-stability criterion.
  - DEMO SURROGATES (replace with DFT+U four-state values or literature for real predictions):
      * |J1(Ni-Ni)| = 19 meV, |J1(Fe-Ni)| = 9.5 meV: superexchange estimates, not DFT (derivation
        and uncertainty, about +-30%, in docs/physics_dossier.yaml). J(Ni-Ni) scales NiO's measured
        19 meV to BiFeO3's bond angle and length; J(Fe-Ni) is the geometric mean of the
        sigma-path bond energies. Any non-negative couplings run: if Ni-Ni outweighs Fe-Ni (no
        species dominates), the oracle's clauses block more sites and pruning is weaker, but the
        answers stay exact. Only a ferromagnetic (negative) coupling is refused, since the
        AFM -> FM stiffness mapping needs W >= 0.
      * min_rho_rel per strain knob: placeholder exchange-stiffness floors, best read as a margin
        for long-range AFM order surviving dilution (bulk T_N ~ 640-650 K). They do NOT model
        cycloid unwinding: Gross et al. (2017) image an intact cycloid in BFO on DyScO3 at ~0.4%
        compressive strain; strain acts through single-ion anisotropy, which this model omits.
  - GEOMETRY SURROGATE: a pseudo-cubic single-sublattice B cell (spglib finds centrosymmetric
    R-3m) instead of polar R3c (Kubel & Schmid 1990). Symmetry breaking therefore merges motifs
    that differ only by inversion, which is consistent with this model (every gate and the
    stiffness are inversion-invariant) but would not be for a polar observable.

CELL: 4x2x2 pseudocubic B-site supercell (16 sites). On a 2x2x2 cell, cutting magnetic percolation
needs 4 d0 ions, and charge neutrality then forces the other 4 sites to Ni2+ (no Fe3+ left), which
the mean-spin gate prunes, so the percolation check could never fire. In 4x2x2 a full 2x2 layer of
d0 ions cuts the 4-long axis with 4 d0 + 4 Ni2+ + 8 Fe3+ (charge 16 + 8 + 24 = 48), which passes
every gate. All periods are even, so the bond graph stays bipartite (needed for the AFM -> FM map).

SOUND PRUNING IN C++: the trial phase phi = 0 bounds the stiffness from above,
rho^(a) <= sum_{e || a} W_e Delta_e^2, and with W_ab <= (v_a + v_b) W_FeFe / 2 and two bonds per site
and axis this gives rho^(a) / rho_bulk^(a) <= mean_i v(s_i) for every axis a. That is an interval gate
on a sublattice mean, so too-soft compositions are pruned mid-search without calling Python.
variational_weights() picks the smallest v it can that satisfies the inequality for any W, so the
gate has no precondition on the couplings. The oracle's clauses need none either (see
stiffest_completion_weights). check_model_preconditions() verifies the geometric assumptions at
startup and raises ValueError if one fails.
"""

from __future__ import annotations
import numpy as np
from pymatgen.core import Lattice, Structure
import mat_sat_cas as msc

# Exchange model (convention in the module docstring). Species order: Fe3+, Ni2+, Ti4+, Zr4+.
SPINS = np.array([2.5, 1.0, 0.0, 0.0])  # Classical S
J_MATRIX = np.array([
    # Fe3+   Ni2+   Ti4+   Zr4+
    [5.30,  9.50,  0.00,  0.00],  # Fe3+: 5.30 meV [LIT Fishman 2017]; Fe-Ni 9.5 [ESTIMATE]
    [9.50, 19.00,  0.00,  0.00],  # Ni2+: Ni-Ni 19.0 [ESTIMATE] (superexchange scaling; dossier)
    [0.00,  0.00,  0.00,  0.00],  # Ti4+ (3d0): no exchange
    [0.00,  0.00,  0.00,  0.00],  # Zr4+ (4d0): no exchange
], dtype=np.float64)
PAIR_WEIGHT = J_MATRIX * np.outer(SPINS, SPINS)  # W_ab = |J_ab| S_a S_b (meV)


def four_state_exchange(e_uu: float, e_dd: float, e_ud: float, e_du: float, s_i: float, s_j: float,
                        n_bonds: int = 1) -> float:
    """
    Exchange J_ij from four collinear DFT+U total energies (four-state method; Xiang et al., PRB 84,
    224429 (2011), as reviewed in Song et al., Natl. Sci. Rev. 6, 642 (2019), Eqs. 6-7). Only the
    spins on sites i and j differ between the four runs: e_uu (both up), e_dd (both down), e_ud
    and e_du (antiparallel). Returns J in the energy unit of the inputs (pass meV to use the
    result in J_MATRIX), with J > 0 antiferromagnetic and each bond counted once, as in this module.

    Song et al.'s Eq. 7 divides by 4 S^2, which holds only for equal spins. For a mixed pair the
    denominator is 4 S_i S_j (Fe-Ni: 4 * 5/2 * 1 = 10); 4 S^2 would be off by 2.5x either way.
    Pass the classical spins of SPINS (e.g. SPINS[0], SPINS[1] for Fe-Ni).

    n_bonds: how many periodic bonds join sites i and j in the cell. In a small cell one site
    meets several images of the other (2 in the pseudocubic 2x2x2 cell, 6 in the R3c primitive
    cell; dft/make_cells.py lists them), and the four-state combination measures their sum.
    """
    energies = (e_uu, e_dd, e_ud, e_du)
    if not all(np.isfinite(e) for e in energies):
        raise ValueError(f"four-state energies must be finite, got {energies}")
    if not (s_i > 0 and s_j > 0 and np.isfinite(s_i) and np.isfinite(s_j)):
        raise ValueError(f"spins must be positive and finite, got S_i = {s_i}, S_j = {s_j}")
    if not (isinstance(n_bonds, (int, np.integer)) and n_bonds >= 1):
        raise ValueError(f"n_bonds must be a positive integer, got {n_bonds}")
    return (e_uu + e_dd - e_ud - e_du) / (4.0 * s_i * s_j * n_bonds)


# =====================================================================
# 1. PERIODIC BOND EXTRACTION & EXACT 3D HELICITY MODULUS (NO ODE LOOP)
# =====================================================================
def extract_periodic_bonds(structure: Structure, cutoff_A: float):
    """
    Extracts all distinct undirected nearest-neighbor periodic bonds once at startup.
    Handles multi-image periodic bonds in small supercells (e.g., both +0.5 and -0.5
    wrapping bonds in a 2x2x2 cell) without double-counting.
    """
    frac = np.asarray(structure.frac_coords, dtype=np.float64)
    all_nbrs = structure.get_all_neighbors(cutoff_A)

    bond_i, bond_j, bond_delta = [], [], []
    seen = set()

    for i, nbrs in enumerate(all_nbrs):
        for nbr in nbrs:
            j = int(nbr.index)
            img = tuple(int(round(x)) for x in nbr.image)
            if i == j and img == (0, 0, 0):
                continue
            # Canonicalize undirected edge orientation: i < j, or i == j with img > (0,0,0)
            if i > j or (i == j and img < (0, 0, 0)):
                continue
            key = (i, j, img)
            if key in seen:
                continue
            seen.add(key)

            delta = (frac[j] + np.asarray(img, dtype=np.float64)) - frac[i]
            bond_i.append(i)
            bond_j.append(j)
            bond_delta.append(delta)

    return (
        np.asarray(bond_i, dtype=np.int64),
        np.asarray(bond_j, dtype=np.int64),
        np.asarray(bond_delta, dtype=np.float64),
    )


def assert_bipartite(bond_i: np.ndarray, bond_j: np.ndarray, n_spatial: int) -> None:
    """
    The phase-stiffness model treats the G-type antiferromagnet as a ferromagnet after flipping
    every other spin. That gauge map only exists on a bipartite bond graph; an odd supercell
    period (e.g. 3x3x3) would make the model silently wrong.
    """
    colour = [-1] * n_spatial
    adj = [[] for _ in range(n_spatial)]
    for a, b in zip(bond_i.tolist(), bond_j.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    for start in range(n_spatial):
        if colour[start] >= 0:
            continue
        colour[start] = 0
        stack = [start]
        while stack:
            a = stack.pop()
            for b in adj[a]:
                if colour[b] < 0:
                    colour[b] = 1 - colour[a]
                    stack.append(b)
                elif colour[b] == colour[a]:
                    raise ValueError("B-site bond graph is not bipartite (odd supercell period?); "
                                     "the AFM -> FM stiffness mapping does not apply")


def compute_helicity_modulus(
    chosen_spatial: np.ndarray,
    bond_i: np.ndarray,
    bond_j: np.ndarray,
    bond_delta: np.ndarray,
    pair_weight: np.ndarray,
    n_spatial: int,
    bond_weight: np.ndarray | None = None,
) -> np.ndarray:
    """
    Computes exact 3D spin-wave stiffness (helicity modulus) rho_s along crystal axes (a, b, c)
    in a single symmetric eigendecomposition (~10-20 us for N=8..16).

    Minimizes E(phi) = sum_e W_e * (phi_j - phi_i + Delta_e)^2 = c - b^T L^+ b.
    Non-decreasing in every W_e >= 0 (Rayleigh's Monotonicity Law: a minimum of functions that
    are each non-decreasing in W_e).
    """
    w = pair_weight[chosen_spatial[bond_i], chosen_spatial[bond_j]] if bond_weight is None else bond_weight

    L = np.zeros((n_spatial, n_spatial), dtype=np.float64)
    np.add.at(L, (bond_i, bond_i), w)
    np.add.at(L, (bond_j, bond_j), w)
    np.add.at(L, (bond_i, bond_j), -w)
    np.add.at(L, (bond_j, bond_i), -w)

    B = np.zeros((n_spatial, 3), dtype=np.float64)
    w_delta = w[:, None] * bond_delta
    np.add.at(B, bond_i, w_delta)
    np.add.at(B, bond_j, -w_delta)

    c = np.sum(w[:, None] * (bond_delta ** 2), axis=0)

    evals, evecs = np.linalg.eigh(L)
    nz = evals > 1e-10 * max(1.0, float(evals[-1]))  # Zero modes, relative to the spectrum
    if np.any(nz):
        proj = evecs[:, nz].T @ B
        relax = np.sum((proj ** 2) / evals[nz, None], axis=0)
    else:
        relax = np.zeros(3, dtype=np.float64)

    return np.maximum(0.0, c - relax)


def check_model_preconditions(pair_weight, bond_i, bond_j, bond_delta, n_spatial, rho_bulk):
    """
    Raises ValueError unless every assumption behind the sound pruning holds. Explicit checks
    rather than assert, which `python -O` strips.
      * W finite, non-negative, symmetric, W_FeFe > 0 -> Rayleigh monotonicity applies
      * every bond along exactly one lattice axis, two bond ends per site and axis, and no
        relaxation in the all-Fe reference           -> variational stiffness gate
    No condition on the relative sizes of the couplings: see variational_weights and
    stiffest_completion_weights.
    """
    W = pair_weight
    if not np.all(np.isfinite(W)) or np.any(W < 0) or not np.array_equal(W, W.T) or not W[0, 0] > 0:
        raise ValueError("pair_weight must be finite, non-negative, exactly symmetric, with W_FeFe > 0")
    for axis in range(3):
        along = np.abs(bond_delta[:, axis]) > 1e-9
        others = np.abs(np.delete(bond_delta, axis, axis=1)) > 1e-9
        if np.any(along & np.any(others, axis=1)):
            raise ValueError("a bond is not parallel to a single lattice axis")
        ends = np.bincount(bond_i[along], minlength=n_spatial) + np.bincount(bond_j[along], minlength=n_spatial)
        if not np.all(ends == 2):
            raise ValueError(f"every site needs exactly two bonds along axis {axis}")
    c_bulk = W[0, 0] * np.sum(bond_delta ** 2, axis=0)
    if not np.allclose(rho_bulk, c_bulk, rtol=1e-12, atol=0.0):
        raise ValueError("the all-Fe reference relaxes; rho_bulk != unrelaxed energy")


def variational_weights(pair_weight, reference=0):
    """
    Per-species v for the variational gate: v_a + v_b >= 2 W_ab / W_ref for every pair, as small as
    this greedy pass gets it. Starts from v = diag(W) / W_ref (tight whenever W_ab <= (W_aa + W_bb) / 2,
    which the geometric-mean superexchange rule always satisfies) and raises entries only where a
    pair needs it, never the reference's own v = 1. Any v meeting the inequality gives a valid
    (if looser) bound, so the result is checked rather than trusted.
    """
    W = np.asarray(pair_weight, dtype=np.float64) / pair_weight[reference, reference]
    v = np.diag(W).copy()
    n = len(v)
    for _ in range(4 * n * n):
        changed = False
        for a in range(n):
            for b in range(a, n):
                deficit = 2.0 * W[a, b] - (v[a] + v[b])
                if deficit <= 0.0:
                    continue
                changed = True
                if a == reference:
                    v[b] += deficit
                elif b == reference:
                    v[a] += deficit
                else:
                    v[a] += deficit / 2
                    v[b] += deficit / 2
        if not changed:
            break
    v = v * (1.0 + 1e-12)  # Rounding margin: a slightly larger v only loosens the bound
    if not np.all(v[:, None] + v[None, :] >= 2.0 * W):
        raise ValueError("internal error: variational weights do not satisfy v_a + v_b >= 2 W_ab")
    return v


def stiffest_completion_weights(chosen_spatial, open_sites, bond_i, bond_j, pair_weight):
    """
    Bond weights of the stiffest completion: bonds between fixed sites keep W of their species;
    a bond with one open end gets the largest entry of the fixed end's row of W, one with two
    open ends the largest entry of W. rho is non-decreasing in every W_e, so this bounds every
    completion. Species on open sites are ignored.
    """
    row_max = pair_weight.max(axis=1)
    oi, oj = open_sites[bond_i], open_sites[bond_j]
    w = pair_weight[chosen_spatial[bond_i], chosen_spatial[bond_j]].copy()
    w[oi & ~oj] = row_max[chosen_spatial[bond_j]][oi & ~oj]
    w[~oi & oj] = row_max[chosen_spatial[bond_i]][~oi & oj]
    w[oi & oj] = pair_weight.max()
    return w


def maximal_species(pair_weight):
    """Species at least as strong as every species against every partner (a site holding one
    never needs to be part of a clause). Fe3+ is the only one while it dominates."""
    W = pair_weight
    return np.array([bool(np.all(W[s][None, :] >= W)) for s in range(len(W))])


# =====================================================================
# 2. CRYSTAL TOPOLOGY & GROUNDED PARAMETERS
# =====================================================================
def perovskite_fixed_sites(lattice, cell):
    """Bi3+ (A site) and O2- (face centres) of the pseudo-cubic perovskite, for complete CIFs."""
    from pymatgen.core import Species
    unit = Structure(lattice, [Species("Bi", 3)] + [Species("O", -2)] * 3,
                     [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    return unit * tuple(cell)


def run(use_native: bool = True, max_solutions: int = 10, verbose: bool = True,
        prune_partial: bool = True, cell=(4, 2, 2), cif_dir=None):
    """Builds and solves the demo. Returns (solutions, engine, oracle_counts).

    use_native=True uses the C++ HelicityStiffnessOracle (same physics and clauses, no GIL, no
    per-call Python overhead); False uses the pure-Python reference oracle below.
    prune_partial (native only) also rules out subtrees whose stiffest possible completion is
    already too soft, before a full assignment exists. `cell` is the supercell (even periods).
    cif_dir: if given, writes one CIF per solution there (B sites plus fixed Bi3+ and O2-).
    """
    # Pseudocubic BiFeO3 4x2x2 B-site supercell (a = 3.96 A, alpha = 89.4 deg); see CELL above
    lat = Lattice.rhombohedral(a=3.96, alpha=89.4)
    b_supercell = Structure(lat, ["Fe"], [[0.5, 0.5, 0.5]]) * tuple(cell)
    n_spatial = len(b_supercell)  # 16 B-sites

    # Species 0 (Fe3+) is the reference: stiffness is measured relative to undoped BiFeO3
    b_ions = [
        #              symbol  charge  Shannon(VI)r   S     is_mag
        msc.SpeciesDef("Fe3+", +3, {"r": 0.645, "spin": 2.5, "is_mag": 1.0}),  # 3d5 HS
        msc.SpeciesDef("Ni2+", +2, {"r": 0.690, "spin": 1.0, "is_mag": 1.0}),  # 3d8
        msc.SpeciesDef("Ti4+", +4, {"r": 0.605, "spin": 0.0, "is_mag": 0.0}),  # 3d0 nonmagnetic
        msc.SpeciesDef("Zr4+", +4, {"r": 0.720, "spin": 0.0, "is_mag": 0.0}),  # 4d0 nonmagnetic
    ]

    # Bond weights from the module-level exchange model; the species' spin props must agree
    spins = np.array([sp.props["spin"] for sp in b_ions], dtype=np.float64)
    if not np.array_equal(spins, SPINS):
        raise ValueError("SpeciesDef spin values disagree with SPINS")
    pair_weight = PAIR_WEIGHT.copy()

    # Upper-bound weight per species for the variational stiffness gate (relative to W_FeFe)
    v_bound = variational_weights(pair_weight)
    for sp, w in zip(b_ions, v_bound):
        props = dict(sp.props)  # nanobind returns a copy of the map: assign it back
        props["w_bound"] = float(w)
        sp.props = props

    # Virtual epitaxial-strain knob (is_spatial=False -> preserves all 3D spglib symmetries)
    # min_rho_rel: [SURROGATE] exchange-stiffness floor per strain state (an AFM-order margin, not
    # a cycloid-unwinding criterion; see the module docstring)
    strain_states = [
        msc.SpeciesDef("Bulk_0pct",     0, {"min_rho_rel": 0.30, "tol_shift": 0.000}),
        msc.SpeciesDef("Comp_0_5pct",   0, {"min_rho_rel": 0.55, "tol_shift": 0.004}),
        msc.SpeciesDef("Tens_0_5pct",   0, {"min_rho_rel": 0.40, "tol_shift": 0.002}),
    ]

    topo = msc.topology_from_pymatgen(
        b_supercell,
        sublattice_species={"B": b_ions},
        site_sublattice_labels=["B"] * n_spatial,
        neighbor_cutoff_A=4.1,
        extra_virtual_sublattices={"Strain": strain_states},
    )
    # Look the knob up rather than assuming it was appended after the spatial sites
    strain_site_idx = next(sl for sl in topo.sublattices if sl.name == "Strain").site_indices[0]

    # Precompute periodic bond arrays & bulk BiFeO3 reference helicity modulus once
    bond_i, bond_j, bond_delta = extract_periodic_bonds(b_supercell, cutoff_A=4.1)
    assert_bipartite(bond_i, bond_j, n_spatial)
    rho_bulk = compute_helicity_modulus(
        np.zeros(n_spatial, dtype=np.int64), bond_i, bond_j, bond_delta, pair_weight, n_spatial
    )
    if not np.all(rho_bulk > 0.0):
        raise ValueError("bulk reference has zero stiffness along some axis")
    check_model_preconditions(pair_weight, bond_i, bond_j, bond_delta, n_spatial, rho_bulk)

    # =====================================================================
    # 3. DISCRETE CONSTRAINTS + MEAN-FIELD INTERVAL GATES (C++20 HOT LOOP)
    # =====================================================================
    engine = msc.InorganicSatCasEngine(topo)
    engine.add_charge_neutrality(target_net_charge=n_spatial * 3)  # Balance 16 Bi3+ & 48 O2-
    engine.enable_space_group_symmetry_breaking(symprec=1e-3)

    # Lock-and-key: forbid nearest-neighbor oversized Zr4+ strain dimers
    engine.add_local_pair_lock(
        name="no_nearest_neighbor_Zr_dimers",
        max_distance_A=4.1,
        rule=lambda s1, s2, _d: not (s1.symbol == "Zr4+" and s2.symbol == "Zr4+"),
    )

    # Gate 1: Goldschmidt tolerance factor using Shannon (1976) Bi3+(VIII)=1.17 A, O2-(VI)=1.40 A
    # Bulk BiFeO3 sits at t = 0.8886; require t in [0.878 - tol_shift, 1.00]. A window relative to
    # bulk (CN8 proxy, no CN12 Bi3+ radius exists), not an absolute stability criterion
    t_expr = "(1.17 + 1.40) / (sqrt(2) * (mean_B_r + 1.40))"
    engine.add_symbolic_interval_gate("goldschmidt_lo", f"0.878 - mean_Strain_tol_shift - ({t_expr})")
    engine.add_symbolic_interval_gate("goldschmidt_hi", f"({t_expr}) - 1.00")

    # Gate 2: Mean magnetic dilution floor: at most 37.5% (6 of 16) d0 sites. A full 2x2 layer of
    # 4 d0 ions cuts percolation along the 4-long axis, so the oracle's Mode A can now fire.
    engine.add_symbolic_interval_gate("magnetic_fraction_min", "0.625 - mean_B_is_mag")

    # Gate 3: Mean spin moment floor (keeps room-temperature ordering window)
    engine.add_symbolic_interval_gate("mean_spin_min", "1.00 - mean_B_spin")

    # Gate 4: Variational stiffness upper bound (see SOUND PRUNING above): required stiffness for
    # the strain state must not exceed mean v(s) / W_FeFe, a provable upper bound on rho_rel
    engine.add_symbolic_interval_gate("stiffness_variational_ub", "mean_Strain_min_rho_rel - mean_B_w_bound")

    # =====================================================================
    # 4. 3D ARRANGEMENT-DEPENDENT ORACLE (RAYLEIGH-MONOTONE CONFLICT CORES)
    # =====================================================================
    mode_counts = {"A": 0, "B": 0, "ok": 0}

    def verify_3d_spin_stiffness(chosen_species, cpp_topo):
        spatial_arr = np.asarray(chosen_species[:n_spatial], dtype=np.int64)
        strain_sp = chosen_species[strain_site_idx]
        req_rho_rel = strain_states[strain_sp].props["min_rho_rel"]

        rho = compute_helicity_modulus(
            spatial_arr, bond_i, bond_j, bond_delta, pair_weight, n_spatial
        )
        rho_rel = rho / rho_bulk
        min_axis_stiffness = float(np.min(rho_rel))
        mode_counts["A" if min_axis_stiffness <= 1e-9 else "B" if min_axis_stiffness < req_rho_rel else "ok"] += 1

        maximal = maximal_species(pair_weight)
        block = [-cpp_topo.site_var(i, int(spatial_arr[i])) for i in range(n_spatial) if not maximal[spatial_arr[i]]]

        # Failure Mode A: 3D magnetic percolation severed along at least one crystal axis.
        # Blocking only the zero-coupling (d0) sites is sound only if they cut it on their own (a
        # zero W between two magnetic species can cut too), so check their stiffest completion
        if min_axis_stiffness <= 1e-9:
            zero_row = np.all(pair_weight == 0.0, axis=1)
            d0_sites = [i for i in range(n_spatial) if zero_row[spatial_arr[i]]]
            if d0_sites:
                w = stiffest_completion_weights(spatial_arr, ~zero_row[spatial_arr], bond_i, bond_j, pair_weight)
                if float(np.min(compute_helicity_modulus(spatial_arr, bond_i, bond_j, bond_delta, pair_weight,
                                                         n_spatial, bond_weight=w) / rho_bulk)) <= 1e-9:
                    return [-cpp_topo.site_var(i, int(spatial_arr[i])) for i in d0_sites]
            # Otherwise this crystal is the stiffest completion of its sites not on a maximal
            # species, so all of those completions are cut too; a cut is rejected whatever the
            # strain knob says
            return block or [-cpp_topo.site_var(i, int(chosen_species[i])) for i in range(len(chosen_species))]

        # Failure Mode B: percolating, but too soft for this strain state. Same argument: every
        # assignment that keeps the blocked sites is at most as stiff as this one
        if min_axis_stiffness < req_rho_rel:
            return block + [-cpp_topo.site_var(strain_site_idx, int(strain_sp))]

        return []  # Verified 3D percolating & stiff!

    native = None
    if use_native:
        native = engine.add_helicity_stiffness_oracle(
            sublattice="B",
            pair_weight=pair_weight.tolist(),
            bonds=[(int(i), int(j), *map(float, d)) for i, j, d in zip(bond_i, bond_j, bond_delta)],
            knob_sublattice="Strain",
            requirement_property="min_rho_rel",
            dominant_species=0,
            zero_tol=1e-9,
            prune_partial=prune_partial,
        )
    else:
        engine.add_full_model_oracle(verify_3d_spin_stiffness)

    # =====================================================================
    # 5. SOLVE & REPORT
    # =====================================================================
    solutions = engine.solve(max_solutions=max_solutions)
    if native is not None:
        c = native.counts
        mode_counts.update(A=c["percolation_cut"], B=c["too_soft"], ok=c["accepted"])
    if native is not None:
        mode_counts["partial_pruned"] = native.counts["partial_pruned"]
    if cif_dir is not None:
        import pathlib
        out = pathlib.Path(cif_dir)
        out.mkdir(parents=True, exist_ok=True)
        fixed = perovskite_fixed_sites(lat, cell)
        for idx, sol in enumerate(solutions, 1):
            msc.solution_to_cif(sol, topo, out / f"bfo_motif_{idx:04d}.cif", fixed_sites=fixed)
    if not verbose:
        return solutions, engine, dict(mode_counts)
    print(f"Space group: {engine.spacegroup_symbol} ({engine.num_symmetries} automorphisms)")
    print(f"Found {len(solutions)} canonical verified motifs:")
    for idx, sol in enumerate(solutions, 1):
        spatial_arr = np.asarray(sol.species_per_site[:n_spatial], dtype=np.int64)
        rho_rel = compute_helicity_modulus(
            spatial_arr, bond_i, bond_j, bond_delta, pair_weight, n_spatial
        ) / rho_bulk
        print(
            f"  [{idx:02d}] B-sites: {sol.symbols_per_site[:n_spatial]} "
            f"| Strain: {sol.symbols_per_site[strain_site_idx]:<11} "
            f"| rho_rel(a,b,c) = {np.round(rho_rel, 3)}"
        )

    st = engine.stats
    print(
        f"Stats -> Interval conflicts: {st.interval_conflicts}, "
        f"Symmetry conflicts: {st.symmetry_conflicts}, "
        f"Propagations: {st.theory_propagations}, "
        f"Lazy reasons: {st.lazy_reasons_materialized}, "
        f"3D Oracle calls: {st.full_oracle_calls}"
    )
    print(f"Oracle ({'native C++' if use_native else 'Python'}) verdicts -> percolation cut (Mode A): "
          f"{mode_counts['A']}, too soft (Mode B): {mode_counts['B']}, verified: {mode_counts['ok']}")
    return solutions, engine, dict(mode_counts)


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--python-oracle", action="store_true", help="use the pure-Python reference oracle")
    ap.add_argument("--max-solutions", type=int, default=10)
    ap.add_argument("--cif-dir", help="write each solved motif as a CIF (with Bi and O) into this directory")
    args = ap.parse_args()
    run(use_native=not args.python_oracle, max_solutions=args.max_solutions, cif_dir=args.cif_dir)


if __name__ == "__main__":
    main()