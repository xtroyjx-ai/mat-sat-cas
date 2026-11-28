// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#include "mat_sat_cas/stiffness_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace mat_sat_cas {

namespace {

constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

std::size_t find_sublattice(const CrystalTopology& topo, const std::string& name) {
    for (std::size_t s = 0; s < topo.sublattices.size(); ++s) {
        if (topo.sublattices[s].name == name) return s;
    }
    throw std::invalid_argument("Stiffness oracle: no sublattice named '" + name + "'.");
}

// In-place Cholesky solve of the SPD system A x = rhs (A is n x n row-major, rhs n x 3)
void cholesky_solve(std::vector<double>& a, std::size_t n, std::vector<double>& rhs) {
    for (std::size_t k = 0; k < n; ++k) {
        double d = a[k * n + k];
        for (std::size_t p = 0; p < k; ++p) d -= a[k * n + p] * a[k * n + p];
        if (!(d > 0.0)) throw std::runtime_error("Stiffness oracle: reduced Laplacian not positive definite.");
        const double l = std::sqrt(d);
        a[k * n + k] = l;
        for (std::size_t r = k + 1; r < n; ++r) {
            double v = a[r * n + k];
            for (std::size_t p = 0; p < k; ++p) v -= a[r * n + p] * a[k * n + p];
            a[r * n + k] = v / l;
        }
    }
    for (std::size_t c = 0; c < 3; ++c) {
        for (std::size_t r = 0; r < n; ++r) {  // L y = b
            double v = rhs[r * 3 + c];
            for (std::size_t p = 0; p < r; ++p) v -= a[r * n + p] * rhs[p * 3 + c];
            rhs[r * 3 + c] = v / a[r * n + r];
        }
        for (std::size_t r = n; r-- > 0;) {  // L^T x = y
            double v = rhs[r * 3 + c];
            for (std::size_t p = r + 1; p < n; ++p) v -= a[p * n + r] * rhs[p * 3 + c];
            rhs[r * 3 + c] = v / a[r * n + r];
        }
    }
}

} // namespace

HelicityStiffnessOracle::HelicityStiffnessOracle(const CrystalTopology& topo, StiffnessOracleSpec spec)
    : dominant_(spec.dominant_species), zero_tol_(spec.zero_tol) {

    if (!std::isfinite(zero_tol_) || zero_tol_ < 0.0) {
        throw std::invalid_argument("Stiffness oracle: zero_tol must be finite and >= 0.");
    }

    const std::size_t sub = find_sublattice(topo, spec.sublattice);
    const auto& sl = topo.sublattices[sub];
    sites_ = sl.site_indices;
    n_species_ = sl.species.size();
    local_of_.assign(topo.sites.size(), kNone);
    for (std::size_t k = 0; k < sites_.size(); ++k) local_of_[sites_[k]] = k;

    // Preconditions of the conflict-clause soundness arguments
    const auto& W = spec.pair_weight;
    if (W.size() != n_species_) throw std::invalid_argument("Stiffness oracle: pair_weight must be n_species x n_species.");
    w_.assign(n_species_ * n_species_, 0.0);
    for (std::size_t a = 0; a < n_species_; ++a) {
        if (W[a].size() != n_species_) throw std::invalid_argument("Stiffness oracle: pair_weight must be square.");
        for (std::size_t b = 0; b < n_species_; ++b) {
            const double v = W[a][b];
            if (!std::isfinite(v) || v < 0.0) throw std::invalid_argument("Stiffness oracle: pair_weight must be finite and >= 0.");
            if (W[b][a] != v) throw std::invalid_argument("Stiffness oracle: pair_weight must be exactly symmetric.");
            w_[a * n_species_ + b] = v;
        }
    }
    if (dominant_ >= n_species_) throw std::invalid_argument("Stiffness oracle: dominant_species out of range.");
    // Bounds for the stiffest completion: a bond with one open end can weigh at most the largest
    // entry of the other end's row, a bond with two open ends at most the largest entry of W
    row_max_.assign(n_species_, 0.0);
    for (std::size_t a = 0; a < n_species_; ++a)
        for (std::size_t b = 0; b < n_species_; ++b) row_max_[a] = std::max(row_max_[a], W[a][b]);
    w_max_ = *std::max_element(row_max_.begin(), row_max_.end());
    // Maximal species: at least as strong as every species against every partner. A site holding
    // one can be left out of a clause, because no other species could make that site stiffer.
    // (When one species dominates, as Fe3+ does in BiFeO3, it is the only maximal one.)
    maximal_.assign(n_species_, 1);
    for (std::size_t s = 0; s < n_species_; ++s)
        for (std::size_t k = 0; k < n_species_ && maximal_[s]; ++k)
            for (std::size_t b = 0; b < n_species_; ++b)
                if (W[s][b] < W[k][b]) {
                    maximal_[s] = 0;
                    break;
                }
    zero_coupling_.assign(n_species_, 0);
    for (std::size_t a = 0; a < n_species_; ++a)
        zero_coupling_[a] = std::all_of(W[a].begin(), W[a].end(), [](double v) { return v == 0.0; });

    bonds_.reserve(spec.bonds.size());
    for (const auto& b : spec.bonds) {
        if (b.i >= local_of_.size() || b.j >= local_of_.size() || local_of_[b.i] == kNone || local_of_[b.j] == kNone) {
            throw std::invalid_argument("Stiffness oracle: bond endpoint not on sublattice '" + spec.sublattice + "'.");
        }
        for (double d : b.delta)
            if (!std::isfinite(d)) throw std::invalid_argument("Stiffness oracle: non-finite bond delta.");
        bonds_.push_back({local_of_[b.i], local_of_[b.j], b.delta});
    }

    const std::size_t knob_sub = find_sublattice(topo, spec.knob_sublattice);
    const auto& ks = topo.sublattices[knob_sub];
    if (ks.site_indices.size() != 1) throw std::invalid_argument("Stiffness oracle: knob sublattice must have one site.");
    knob_site_ = ks.site_indices[0];
    for (const auto& sp : ks.species) {
        const auto it = sp.props.find(spec.requirement_property);
        if (it == sp.props.end()) {
            throw std::invalid_argument("Stiffness oracle: knob species '" + sp.symbol + "' lacks property '" +
                                        spec.requirement_property + "'.");
        }
        if (!std::isfinite(it->second)) {
            throw std::invalid_argument("Stiffness oracle: non-finite requirement on knob species '" + sp.symbol + "'.");
        }
        requirement_.push_back(it->second);
    }

    if (spec.require_bipartite) {  // 2-colour the bond graph
        std::vector<std::vector<std::size_t>> adj(sites_.size());
        for (const auto& e : bonds_) {
            if (e.i == e.j) throw std::invalid_argument("Stiffness oracle: a self-image bond makes the bond graph non-bipartite.");
            adj[e.i].push_back(e.j);
            adj[e.j].push_back(e.i);
        }
        std::vector<int> colour(sites_.size(), -1);
        std::vector<std::size_t> stack;
        for (std::size_t s0 = 0; s0 < sites_.size(); ++s0) {
            if (colour[s0] >= 0) continue;
            colour[s0] = 0;
            stack.push_back(s0);
            while (!stack.empty()) {
                const std::size_t u = stack.back();
                stack.pop_back();
                for (std::size_t v : adj[u]) {
                    if (colour[v] < 0) {
                        colour[v] = 1 - colour[u];
                        stack.push_back(v);
                    } else if (colour[v] == colour[u]) {
                        throw std::invalid_argument("Stiffness oracle: bond graph is not bipartite (odd supercell "
                                                    "period?); the antiferromagnet -> ferromagnet mapping does not apply. "
                                                    "Pass require_bipartite=false only for a ferromagnetic model.");
                    }
                }
            }
        }
    }

    const std::vector<std::size_t> reference(sites_.size(), dominant_);
    rho_reference_ = absolute_stiffness(reference);
    for (double r : rho_reference_)
        if (!(r > 0.0)) throw std::invalid_argument("Stiffness oracle: reference structure has zero stiffness.");
}

std::array<double, 3> HelicityStiffnessOracle::absolute_stiffness(std::span<const std::size_t> sp) const {
    std::vector<double> w(bonds_.size());
    for (std::size_t k = 0; k < bonds_.size(); ++k) w[k] = w_[sp[bonds_[k].i] * n_species_ + sp[bonds_[k].j]];
    return stiffness_of(w);
}

std::array<double, 3> HelicityStiffnessOracle::stiffest_completion(std::span<const std::size_t> sp,
                                                                   const std::vector<char>& open) const {
    std::vector<double> w(bonds_.size());
    for (std::size_t k = 0; k < bonds_.size(); ++k) {
        const auto& e = bonds_[k];
        const bool oi = open[e.i], oj = open[e.j];
        w[k] = (oi && oj) ? w_max_ : oi ? row_max_[sp[e.j]] : oj ? row_max_[sp[e.i]] : w_[sp[e.i] * n_species_ + sp[e.j]];
    }
    return stiffness_of(w);
}

double HelicityStiffnessOracle::min_relative(const std::array<double, 3>& rho) const noexcept {
    return std::min({rho[0] / rho_reference_[0], rho[1] / rho_reference_[1], rho[2] / rho_reference_[2]});
}

std::array<double, 3> HelicityStiffnessOracle::stiffness_of(std::span<const double> bond_w) const {
    const std::size_t n = sites_.size();
    std::array<double, 3> c{};
    std::vector<double> b(n * 3, 0.0);
    std::vector<std::size_t> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    const auto find = [&parent](std::size_t x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };

    for (std::size_t k = 0; k < bonds_.size(); ++k) {
        const auto& e = bonds_[k];
        const double w = bond_w[k];
        if (w == 0.0) continue;
        for (int a = 0; a < 3; ++a) {
            c[a] += w * e.delta[a] * e.delta[a];
            b[e.i * 3 + a] += w * e.delta[a];
            b[e.j * 3 + a] -= w * e.delta[a];
        }
        parent[find(e.i)] = find(e.j);
    }

    // relax = b^T L^+ b, summed over components; within a component, b sums to zero, so the
    // grounded solution differs from L^+ b only by a constant that b is orthogonal to
    std::array<double, 3> relax{};
    std::vector<std::size_t> comp_index(n, kNone);
    std::vector<std::vector<std::size_t>> comps;
    for (std::size_t v = 0; v < n; ++v) {
        const std::size_t r = find(v);
        if (comp_index[r] == kNone) {
            comp_index[r] = comps.size();
            comps.emplace_back();
        }
        comps[comp_index[r]].push_back(v);
    }
    // Bucket bonds by component once (instead of rescanning every bond per component)
    std::vector<std::vector<std::size_t>> comp_bonds(comps.size());
    for (std::size_t b_idx = 0; b_idx < bonds_.size(); ++b_idx) {
        const auto& e = bonds_[b_idx];
        if (e.i == e.j || bond_w[b_idx] == 0.0) continue;
        comp_bonds[comp_index[find(e.i)]].push_back(b_idx);
    }
    std::vector<std::size_t> pos_in_comp(n, kNone);
    for (std::size_t c_idx = 0; c_idx < comps.size(); ++c_idx) {
        const auto& comp = comps[c_idx];
        if (comp.size() < 2) continue;
        const std::size_t m = comp.size() - 1;  // Ground comp[0]
        for (std::size_t k = 1; k < comp.size(); ++k) pos_in_comp[comp[k]] = k - 1;
        pos_in_comp[comp[0]] = kNone;
        std::vector<double> lap(m * m, 0.0);
        std::vector<double> rhs(m * 3, 0.0);
        for (std::size_t k = 1; k < comp.size(); ++k)
            for (int a = 0; a < 3; ++a) rhs[(k - 1) * 3 + a] = b[comp[k] * 3 + a];
        for (std::size_t b_idx : comp_bonds[c_idx]) {
            const auto& e = bonds_[b_idx];
            const double w = bond_w[b_idx];
            const std::size_t pi = pos_in_comp[e.i], pj = pos_in_comp[e.j];
            if (pi != kNone) lap[pi * m + pi] += w;
            if (pj != kNone) lap[pj * m + pj] += w;
            if (pi != kNone && pj != kNone) {
                lap[pi * m + pj] -= w;
                lap[pj * m + pi] -= w;
            }
        }
        std::vector<double> x = rhs;
        cholesky_solve(lap, m, x);
        for (std::size_t k = 0; k < m; ++k)
            for (int a = 0; a < 3; ++a) relax[a] += rhs[k * 3 + a] * x[k * 3 + a];
    }
    std::array<double, 3> rho{};
    for (int a = 0; a < 3; ++a) rho[a] = std::max(0.0, c[a] - relax[a]);
    return rho;
}

std::array<double, 3> HelicityStiffnessOracle::relative_stiffness(std::span<const std::size_t> species_per_site) const {
    // Callable from Python with arbitrary input: validate before indexing
    if (species_per_site.size() != local_of_.size()) {
        throw std::invalid_argument("Stiffness oracle: species_per_site has " + std::to_string(species_per_site.size()) +
                                    " entries, the topology has " + std::to_string(local_of_.size()) + " sites.");
    }
    std::vector<std::size_t> local(sites_.size());
    for (std::size_t k = 0; k < sites_.size(); ++k) {
        local[k] = species_per_site[sites_[k]];
        if (local[k] >= n_species_) throw std::invalid_argument("Stiffness oracle: species index out of range.");
    }
    const auto rho = absolute_stiffness(local);
    return {rho[0] / rho_reference_[0], rho[1] / rho_reference_[1], rho[2] / rho_reference_[2]};
}

std::vector<int> HelicityStiffnessOracle::check_partial(std::span<const SpeciesMask> domains,
                                                        const CrystalTopology& topo) const {
    const SpeciesMask knob = domains[knob_site_];
    if (!is_singleton(knob)) return {};
    const std::size_t knob_species = min_species(knob);

    // Open: undecided, or decided on a maximal species (no species could do better there). The
    // stiffest completion gives every bond touching an open site its largest possible weight;
    // rho is non-decreasing in every W_e, so no completion is stiffer.
    std::vector<std::size_t> local(sites_.size(), dominant_);
    std::vector<char> open(sites_.size(), 1);
    bool any_fixed = false;
    for (std::size_t k = 0; k < sites_.size(); ++k) {
        const SpeciesMask d = domains[sites_[k]];
        if (is_singleton(d) && !maximal_[min_species(d)]) {
            local[k] = min_species(d);
            open[k] = 0;
            any_fixed = true;
        }
    }
    if (!any_fixed) return {};
    double min_rel;
    try {
        min_rel = min_relative(stiffest_completion(local, open));
    } catch (const std::runtime_error&) {
        return {};  // Numerically unreliable here: never prune on it; the full check decides
    }
    if (!(min_rel < requirement_[knob_species] - kPartialSlack)) return {};

    ++counts_.partial_pruned;
    std::vector<int> clause;
    for (std::size_t k = 0; k < sites_.size(); ++k)
        if (!open[k]) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);
    clause.push_back(-topo.site_vars[knob_site_][knob_species]);
    return clause;
}

std::vector<int> HelicityStiffnessOracle::operator()(std::span<const std::size_t> chosen,
                                                     const CrystalTopology& topo) const {
    const auto rel = relative_stiffness(chosen);
    const double min_rel = std::min({rel[0], rel[1], rel[2]});
    std::vector<int> clause;
    std::vector<std::size_t> local(sites_.size());
    for (std::size_t k = 0; k < sites_.size(); ++k) local[k] = chosen[sites_[k]];
    // Blocks every site that is not on a maximal species: this assignment is then the stiffest
    // completion of the blocked sites, so every assignment the clause forbids is at most as stiff
    const auto block_non_maximal = [&] {
        for (std::size_t k = 0; k < sites_.size(); ++k)
            if (!maximal_[local[k]]) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);
    };
    if (min_rel <= zero_tol_) {
        ++counts_.percolation_cut;
        // Blocking only the zero-coupling sites claims that every completion with them is cut. That
        // holds only if they cause the cut on their own (a zero W between two other species, e.g.
        // W(Ni,Ni) = 0, can cut too), so check their stiffest completion: every other site open
        std::vector<char> open(sites_.size());
        bool any_zero = false;
        for (std::size_t k = 0; k < sites_.size(); ++k) {
            open[k] = !zero_coupling_[local[k]];
            any_zero = any_zero || zero_coupling_[local[k]];
        }
        bool cut_by_zero_sites = false;
        if (any_zero) {
            try {
                cut_by_zero_sites = min_relative(stiffest_completion(local, open)) <= zero_tol_;
            } catch (const std::runtime_error&) {
                cut_by_zero_sites = false;  // Unreliable: use the clause below, sound regardless
            }
        }
        if (cut_by_zero_sites) {
            for (std::size_t k = 0; k < sites_.size(); ++k)
                if (zero_coupling_[local[k]]) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);
            return clause;
        }
        // A cut is rejected whatever the knob says, so the knob is not part of the clause
        block_non_maximal();
        if (clause.empty()) {  // All maximal and cut (degenerate reference): block exactly
            for (std::size_t s = 0; s < chosen.size(); ++s) clause.push_back(-topo.site_vars[s][chosen[s]]);
        }
        return clause;
    }
    if (min_rel < requirement_[chosen[knob_site_]]) {
        ++counts_.too_soft;
        block_non_maximal();
        clause.push_back(-topo.site_vars[knob_site_][chosen[knob_site_]]);
        return clause;
    }
    ++counts_.accepted;
    return clause;
}

} // namespace mat_sat_cas
