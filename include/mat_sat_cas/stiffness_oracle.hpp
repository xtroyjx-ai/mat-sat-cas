// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#pragma once
#include "mat_sat_cas/types.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace mat_sat_cas {

// One periodic bond between two sites of the oriented sublattice. `delta` is the fractional
// displacement from site i to the bonded periodic image of site j (both images of a bond in a
// period-2 cell are separate bonds).
struct PeriodicBond {
    std::size_t i = 0;
    std::size_t j = 0;
    std::array<double, 3> delta{};
};

// Native full-model oracle: phase stiffness (helicity modulus) of an XY-like spin model on the
// actual bond graph, along each lattice axis, relative to the all-`dominant_species` reference.
//
//   rho^(a) = min_phi sum_e W_e (phi_j - phi_i + Delta_e^(a))^2
//
// computed exactly per connected component (W_e > 0) by grounding one node and Cholesky-solving
// the reduced Laplacian. Verdicts and conflict clauses match the BiFeO3 example's Python oracle.
//
// Clauses rest on monotonicity: rho is non-decreasing in every W_e, so the "stiffest completion"
// of some fixed sites (every bond touching another site at its largest possible weight) bounds
// every completion from above. A site on a maximal species (one at least as strong as every
// species against every partner, e.g. Fe3+ when it dominates) never needs fixing.
//   * Mode A, rho_rel <= zero_tol on some axis (percolation cut): if the stiffest completion of
//     the zero-coupling sites is still cut, the clause blocks just those; otherwise it blocks the
//     sites not on a maximal species
//   * Mode B, min_a rho_rel < requirement of the knob species: blocks the sites not on a maximal
//     species, plus the knob
// No species needs to dominate: without a maximal species the clauses block more sites (weaker
// pruning, same answers). The constructor checks W (finite, non-negative, symmetric) and throws
// std::invalid_argument otherwise.
struct StiffnessOracleSpec {
    std::string sublattice;                  // Sublattice whose species index W
    std::vector<std::vector<double>> pair_weight;
    std::vector<PeriodicBond> bonds;          // Global site indices, all on `sublattice`
    std::string knob_sublattice;              // Non-spatial sublattice choosing the requirement
    std::string requirement_property;         // Knob species property, e.g. "min_rho_rel"
    std::size_t dominant_species = 0;         // Reference species (rho_rel = 1 for all of it)
    double zero_tol = 1e-9;
    // The antiferromagnet is mapped to a ferromagnet by flipping every other spin, which needs a
    // bipartite bond graph; set false only for a genuinely ferromagnetic model
    bool require_bipartite = true;
};

class HelicityStiffnessOracle {
public:
    HelicityStiffnessOracle(const CrystalTopology& topo, StiffnessOracleSpec spec);

    // Stiffness along a, b, c relative to the reference, for a full assignment (indexed by site)
    [[nodiscard]] std::array<double, 3> relative_stiffness(std::span<const std::size_t> species_per_site) const;

    // FullCrystalVerifier contract: empty = accept, otherwise a clause violated by the assignment
    [[nodiscard]] std::vector<int> operator()(std::span<const std::size_t> species_per_site,
                                              const CrystalTopology& topo) const;

    // Boundary candidates are never pruned early: a partial assignment is ruled out only if its
    // stiffest completion is below the requirement by more than this (relative stiffness units),
    // so floating-point differences between the partial and the full evaluation cannot matter
    static constexpr double kPartialSlack = 1e-9;

    // PartialAssignmentChecker: once the knob is decided, bound every completion by the stiffest
    // completion of the decided sites not on a maximal species; if even it is too soft (Mode B),
    // no completion passes. Clause: those decided sites plus the knob (all currently true).
    [[nodiscard]] std::vector<int> check_partial(std::span<const SpeciesMask> domains,
                                                 const CrystalTopology& topo) const;

    struct Counts {
        std::size_t percolation_cut = 0;  // Mode A
        std::size_t too_soft = 0;         // Mode B
        std::size_t accepted = 0;
        std::size_t partial_pruned = 0;   // Subtrees ruled out before a full assignment
    };
    [[nodiscard]] const Counts& counts() const noexcept { return counts_; }

private:
    std::vector<std::size_t> sites_;          // Sublattice sites (global indices) in local order
    std::vector<std::size_t> local_of_;       // Global site -> local index (npos if not on it)
    std::size_t n_species_ = 0;
    std::vector<double> w_;                   // Flattened pair_weight
    std::vector<char> zero_coupling_;         // Species whose row of W is all zero
    std::vector<char> maximal_;               // Species with W[s][b] >= W[k][b] for all k, b
    std::vector<double> row_max_;             // max_b W[s][b]
    double w_max_ = 0.0;                      // max over all of W
    std::vector<PeriodicBond> bonds_;         // Local indices
    std::size_t knob_site_ = std::numeric_limits<std::size_t>::max();
    std::vector<double> requirement_;         // Per knob species
    std::size_t dominant_ = 0;
    double zero_tol_ = 1e-9;
    std::array<double, 3> rho_reference_{};
    mutable Counts counts_{};

    [[nodiscard]] std::array<double, 3> absolute_stiffness(std::span<const std::size_t> local_species) const;
    // Bonds touching an open site get their largest possible weight (local species of open sites
    // are ignored)
    [[nodiscard]] std::array<double, 3> stiffest_completion(std::span<const std::size_t> local_species,
                                                            const std::vector<char>& open) const;
    [[nodiscard]] std::array<double, 3> stiffness_of(std::span<const double> bond_weights) const;
    [[nodiscard]] double min_relative(const std::array<double, 3>& rho) const noexcept;
};

} // namespace mat_sat_cas
