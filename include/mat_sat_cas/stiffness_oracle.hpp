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
// the reduced Laplacian. Verdicts and conflict clauses match the BiFeO3 example's Python oracle:
//   * Mode A, rho_rel <= zero_tol on some axis (percolation cut): if the crystal stays cut with
//     every other site set to the dominant species, the cut comes from the zero-coupling sites
//     alone and the clause blocks just those; otherwise it blocks the non-dominant sites (the
//     stiffest completion of them is this assignment, so all of them are cut)
//   * Mode B, min_a rho_rel < requirement of the knob species: rho is non-decreasing in every W_e
//     and the dominant species has the largest coupling to everything, so changing any dominant
//     site can only lower rho; the clause blocks the non-dominant sites plus the knob
// The constructor checks those preconditions (finite, non-negative, symmetric W; dominance) and
// throws std::invalid_argument if one fails.
struct StiffnessOracleSpec {
    std::string sublattice;                  // Sublattice whose species index W
    std::vector<std::vector<double>> pair_weight;
    std::vector<PeriodicBond> bonds;          // Global site indices, all on `sublattice`
    std::string knob_sublattice;              // Non-spatial sublattice choosing the requirement
    std::string requirement_property;         // Knob species property, e.g. "min_rho_rel"
    std::size_t dominant_species = 0;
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

    // PartialAssignmentChecker: once the knob is decided, fill every undecided site with the
    // dominant species. rho is non-decreasing in every W_e and the dominant species maximises every
    // coupling, so this is the stiffest possible completion; if even it is too soft (Mode B), no
    // completion passes. Clause: the decided non-dominant sites plus the knob (all currently true).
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
    std::vector<PeriodicBond> bonds_;         // Local indices
    std::size_t knob_site_ = std::numeric_limits<std::size_t>::max();
    std::vector<double> requirement_;         // Per knob species
    std::size_t dominant_ = 0;
    double zero_tol_ = 1e-9;
    std::array<double, 3> rho_reference_{};
    mutable Counts counts_{};

    [[nodiscard]] std::array<double, 3> absolute_stiffness(std::span<const std::size_t> local_species) const;
};

} // namespace mat_sat_cas
