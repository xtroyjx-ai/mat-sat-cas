// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

// Brute-force equivalence test for the SAT + interval + symmetry core.
//
// For each case, enumerates every assignment of a small B-site supercell (+ one virtual
// strain-mode knob) with a reference evaluator that shares no code with the engine, then checks:
//   A. Symmetry OFF: the engine's solution set == brute-force solution set.
//   B. Symmetry ON:  the number of extracted site permutations is exactly as expected, and the
//      engine returns exactly one lex-min representative per brute-force orbit.
//
// Expected counts were cross-checked with an independent Python enumerator.

#include "mat_sat_cas/engine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using namespace mat_sat_cas;

#define CHECK(cond, msg)                                                          \
    do {                                                                          \
        if (!(cond)) {                                                            \
            std::cerr << "CHECK FAILED: " << #cond << "\n  " << msg << "\n";      \
            std::exit(1);                                                         \
        }                                                                         \
    } while (0)

namespace {

constexpr double kCubicA = 3.96;   // Pseudo-cubic perovskite B-B spacing (A)
constexpr double kNeighborCut = 4.05;
constexpr std::size_t kZr = 3;     // Index of Zr4+ in the B species list

using Config = std::vector<std::size_t>;
// Returns the gate residual (accept iff <= 0) for a full assignment
using RefGate = std::function<double(const Config&, const CrystalTopology&)>;

// Cubic perovskite B-site supercell of nx*ny*nz cells, plus one virtual "Mode" site at the end.
// Shannon (1976) 6-coordinate radii. Formal charges only; no spin parameters.
CrystalTopology make_supercell(int nx, int ny, int nz) {
    CrystalTopology topo;
    const int n[3] = {nx, ny, nz};
    topo.lattice_matrix = {{{nx * kCubicA, 0.0, 0.0}, {0.0, ny * kCubicA, 0.0}, {0.0, 0.0, nz * kCubicA}}};

    std::vector<SpeciesDef> b_species = {
        {"Fe3+", +3, {{"r", 0.645}}},
        {"Ti4+", +4, {{"r", 0.605}}},
        {"Mg2+", +2, {{"r", 0.720}}},
        {"Zr4+", +4, {{"r", 0.720}}},
    };
    std::vector<SpeciesDef> modes = {
        {"ModeA", 0, {{"strain_tol", 0.000}}},
        {"ModeB", 0, {{"strain_tol", 0.008}}},
    };

    std::vector<std::size_t> b_indices;
    for (int ix = 0; ix < nx; ++ix)
        for (int iy = 0; iy < ny; ++iy)
            for (int iz = 0; iz < nz; ++iz) {
                WyckoffSite site;
                site.sublattice_id = 0;
                site.frac_coords = {(ix + 0.5) / nx, (iy + 0.5) / ny, (iz + 0.5) / nz};
                b_indices.push_back(topo.sites.size());
                topo.sites.push_back(site);
            }

    // Minimum-image nearest neighbours. Note: in a period-2 direction +x and -x are the same
    // site, and in a period-1 direction the neighbour is the site itself (skipped), so the
    // coordination is 3 (2x2x2) or 4 (3x3x1), not 6. Both evaluators see the same graph.
    const std::size_t n_b = b_indices.size();
    for (std::size_t i = 0; i < n_b; ++i) {
        for (std::size_t j = 0; j < n_b; ++j) {
            if (i == j) continue;
            double d2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                double diff = topo.sites[i].frac_coords[d] - topo.sites[j].frac_coords[d];
                diff -= std::round(diff);
                const double cart = diff * n[d] * kCubicA;
                d2 += cart * cart;
            }
            const double dist = std::sqrt(d2);
            if (dist < kNeighborCut) topo.sites[i].neighbors.push_back({j, dist});
        }
    }

    WyckoffSite vsite;
    vsite.sublattice_id = 1;
    vsite.frac_coords = {0.0, 0.0, 0.0};
    const std::size_t v_idx = topo.sites.size();
    topo.sites.push_back(vsite);

    SublatticeDef sub_b{"B", b_species, b_indices};
    SublatticeDef sub_v{"Mode", modes, {v_idx}};
    sub_v.is_spatial = false;
    topo.sublattices = {sub_b, sub_v};
    return topo;
}

std::size_t num_b_sites(const CrystalTopology& topo) { return topo.sublattices[0].site_indices.size(); }

// Reference: charge neutrality (avg +3) and no nearest-neighbour Zr-Zr pair
bool ref_discrete_ok(const Config& cfg, const CrystalTopology& topo) {
    const auto& sp = topo.sublattices[0].species;
    const std::size_t n_b = num_b_sites(topo);
    int q = 0;
    for (std::size_t i = 0; i < n_b; ++i) q += sp[cfg[i]].formal_charge;
    if (q != 3 * static_cast<int>(n_b)) return false;
    for (std::size_t i = 0; i < n_b; ++i) {
        if (cfg[i] != kZr) continue;
        for (const auto& e : topo.sites[i].neighbors) {
            if (e.distance_A <= kNeighborCut && cfg[e.target_site] == kZr) return false;
        }
    }
    return true;
}

// Synthetic test constants, not a physical claim: A = 1.38 A is an arbitrary CN12-like A-site
// radius chosen so the gate splits the configuration space (the BiFeO3 example instead uses
// Shannon's CN8 Bi3+ = 1.17 A as a bulk-relative window; Shannon has no CN12 Bi3+ radius).
// Goldschmidt lower bound with A = 1.38 A, X = O2- (1.40 A):
//   t >= 0.945 - strain_tol   <=>   0.945 - strain_tol - t <= 0
// Unlike an upper bound on t, this actually prunes: Mg/Zr-rich cells have t down to ~0.927.
const char* kGoldschmidtExpr =
    "0.945 - mean_Mode_strain_tol - (1.38 + 1.40) / (sqrt(2) * (mean_B_r + 1.40))";

double ref_goldschmidt(const Config& cfg, const CrystalTopology& topo) {
    const auto& sp = topo.sublattices[0].species;
    const std::size_t n_b = num_b_sites(topo);
    double r_sum = 0.0;
    for (std::size_t i = 0; i < n_b; ++i) r_sum += sp[cfg[i]].props.at("r");
    const double t = (1.38 + 1.40) / (std::sqrt(2.0) * (r_sum / n_b + 1.40));
    const double tol = topo.sublattices[1].species[cfg[n_b]].props.at("strain_tol");
    return 0.945 - tol - t;
}

// POW_REAL regression: frac^(1/4) <= 0 holds only for Zr-free cells. The old exp(r*log(x))
// path clamped log's argument to 1e-15, giving a lower bound of ~1.8e-4 at frac = 0 and
// wrongly pruning every Zr-free (i.e. every valid) configuration.
const char* kZrFreeExpr = "frac_B_Zr4_p^(1/4)";

double ref_zr_free(const Config& cfg, const CrystalTopology& topo) {
    const std::size_t n_b = num_b_sites(topo);
    std::size_t n_zr = 0;
    for (std::size_t i = 0; i < n_b; ++i) n_zr += (cfg[i] == kZr);
    return std::pow(static_cast<double>(n_zr) / n_b, 0.25);
}

// LOG regression (found by test_random_differential, seed 248): require at least one Zr via
// log(frac) >= -2.1. At frac == 0 the true value is log(0) = -inf, so the residual is +inf and
// the configuration must be rejected; an interval LOG that "claims nothing" there accepts it.
const char* kZrPresentExpr = "-2.1 - log(frac_B_Zr4_p)";

double ref_zr_present(const Config& cfg, const CrystalTopology& topo) {
    const std::size_t n_b = num_b_sites(topo);
    std::size_t n_zr = 0;
    for (std::size_t i = 0; i < n_b; ++i) n_zr += (cfg[i] == kZr);
    return -2.1 - std::log(static_cast<double>(n_zr) / n_b); // log(0) = -inf -> +inf residual
}

void configure(InorganicSatCasEngine& eng, std::size_t n_b, const std::string& gate_expr) {
    eng.add_charge_neutrality(3 * static_cast<int>(n_b));
    eng.add_local_pair_lock({"no_adj_Zr", kNeighborCut,
        [](const SpeciesDef& a, const SpeciesDef& b, double) {
            return !(a.symbol == "Zr4+" && b.symbol == "Zr4+");
        }});
    eng.add_symbolic_interval_gate("gate", gate_expr);
}

struct Case {
    std::string name;
    int nx, ny, nz;
    std::string gate_expr;
    RefGate ref_gate;
    std::size_t expected_perms;  // Distinct non-identity site permutations
    std::size_t expected_valid;
    std::size_t expected_orbits;
    // Pruning-strength regression budgets (~1.25x the counts at the time of writing). A
    // weakened propagator still returns correct sets but needs more conflicts: disabling the
    // per-species interval probe roughly doubles interval conflicts, and dropping lex frontier
    // propagation raises symmetry conflicts 1.3-1.6x. If a deliberate heuristic change moves
    // these, re-measure and update them (last re-measured after lex-order decisions under
    // symmetry breaking, which cut symmetry conflicts by 30-57%).
    std::size_t max_interval_conflicts;
    std::size_t max_symmetry_conflicts;
};

void run_case(const Case& c) {
    std::cout << "=== " << c.name << " ===\n";
    const CrystalTopology topo = make_supercell(c.nx, c.ny, c.nz);
    const std::size_t n_b = num_b_sites(topo);
    const std::size_t n_sites = topo.sites.size();

    // --- Brute force over 4^n_b * 2 states (mixed radix) ---
    std::vector<std::size_t> radix(n_sites);
    for (std::size_t i = 0; i < n_sites; ++i)
        radix[i] = topo.sublattices[topo.sites[i].sublattice_id].species.size();

    std::set<Config> brute;
    Config cur(n_sites, 0);
    double min_margin = INFINITY;
    while (true) {
        if (ref_discrete_ok(cur, topo)) {
            const double g = c.ref_gate(cur, topo);
            if (g != 0.0) min_margin = std::min(min_margin, std::abs(g));
            if (g <= 0.0) brute.insert(cur);
        }
        std::size_t k = 0;
        while (k < n_sites && ++cur[k] == radix[k]) cur[k++] = 0;
        if (k == n_sites) break;
    }
    std::cout << "[Brute force] valid: " << brute.size() << "  (min |gate| margin "
              << min_margin << ")\n";
    // Interval bounds are outward-rounded, so a residual within rounding of 0 could legally be
    // accepted by the engine but rejected here. Keep the test away from that ambiguity.
    CHECK(min_margin > 1e-9, "gate residual too close to 0 for an exact comparison");
    CHECK(brute.size() == c.expected_valid,
          "brute force disagrees with the Python reference (" << c.expected_valid << ")");

    // --- A. No symmetry breaking: exact set equality ---
    {
        InorganicSatCasEngine eng(topo);
        configure(eng, n_b, c.gate_expr);
        const auto sols = eng.solve(brute.size() + 1);
        std::set<Config> got;
        for (const auto& s : sols) got.insert(s.species_per_site);
        const auto& st = eng.stats();
        std::cout << "[No-sym] found: " << got.size() << "  (interval conflicts "
                  << st.interval_conflicts << ", propagations " << st.theory_propagations
                  << ", lazy reasons " << st.lazy_reasons_materialized
                  << ", leaf gate rejections " << st.leaf_gate_rejections << ")\n";
        CHECK(sols.size() == got.size(), "engine emitted a duplicate solution");
        CHECK(got == brute, "engine solution set != brute force");

        // Pruning strength: propagation must reject every bad completion before the leaf check
        CHECK(st.leaf_gate_rejections == 0,
              st.leaf_gate_rejections << " complete assignments only rejected at the leaf");
        CHECK(st.theory_propagations > 0, "interval probe never forced a literal");
        CHECK(st.interval_conflicts <= c.max_interval_conflicts,
              st.interval_conflicts << " interval conflicts > budget " << c.max_interval_conflicts);
    }

    // --- B. Space-group symmetry breaking: one lex-min representative per orbit ---
    {
        InorganicSatCasEngine eng(topo);
        configure(eng, n_b, c.gate_expr);
        eng.enable_space_group_symmetry_breaking(1e-3);
        const auto* sym = eng.symmetry_info();
        CHECK(sym != nullptr, "symmetry breaker not constructed");

        const auto& perms = sym->permutations();
        std::cout << "[Sym] " << sym->international_symbol() << ", non-identity perms: "
                  << perms.size() << "\n";
        CHECK(perms.size() == c.expected_perms,
              "expected " << c.expected_perms << " site permutations (virtual site breaking "
              "translations would give far fewer)");
        for (const auto& p : perms) {
            CHECK(p[n_b] == n_b, "virtual site is not fixed by a symmetry permutation");
        }

        // The breaker enforces c <=_lex (c o pi) with (c o pi)[i] = c[pi[i]] for all pi, so the
        // canonical solutions are exactly the orbit minima under that action.
        std::set<Config> expected;
        for (const auto& cfg : brute) {
            Config best = cfg;
            Config img(n_sites);
            for (const auto& p : perms) {
                for (std::size_t i = 0; i < n_sites; ++i) img[i] = cfg[p[i]];
                if (img < best) best = img;
            }
            expected.insert(best);
        }
        CHECK(expected.size() == c.expected_orbits,
              "orbit count disagrees with the Python reference (" << c.expected_orbits << ")");

        const auto sols = eng.solve(brute.size() + 1);
        std::set<Config> got;
        for (const auto& s : sols) got.insert(s.species_per_site);
        std::cout << "[Sym] canonical found: " << got.size() << " vs expected orbits: "
                  << expected.size() << "  (symmetry conflicts "
                  << eng.stats().symmetry_conflicts << ", lex propagations "
                  << eng.stats().symmetry_propagations << ", leaf sym rejections "
                  << eng.stats().leaf_symmetry_rejections << ")\n";
        CHECK(sols.size() == got.size(), "engine emitted a duplicate solution");
        CHECK(got == expected, "symmetry breaking missed an orbit or emitted a non-canonical one");

        const auto& st = eng.stats();
        CHECK(st.leaf_symmetry_rejections == 0,
              st.leaf_symmetry_rejections << " non-canonical models only rejected at the leaf");
        CHECK(st.symmetry_propagations > 0, "lex-leader frontier never forced a literal");
        CHECK(st.symmetry_conflicts <= c.max_symmetry_conflicts,
              st.symmetry_conflicts << " symmetry conflicts > budget " << c.max_symmetry_conflicts);
    }
}

} // namespace

int main() {
    const std::vector<Case> cases = {
        // 2x2x2: on a period-2 grid every mirror equals a 1/2 translation, so spglib's 384 ops
        // collapse to 48 distinct site permutations. This cell cannot detect a lost translation.
        {"cubic 2x2x2, Goldschmidt lower bound", 2, 2, 2,
         kGoldschmidtExpr, ref_goldschmidt, 47, 9366, 286, 154, 35},
        // 3x3x1: 16 rotations x 9 translations; the z mirror acts trivially -> 72 permutations.
        // With the virtual site passed to spglib, only the 8 point ops about the origin survive.
        {"tetragonal 3x3x1, Goldschmidt lower bound", 3, 3, 1,
         kGoldschmidtExpr, ref_goldschmidt, 71, 29852, 491, 343, 68},
        {"cubic 2x2x2, POW_REAL zero-endpoint regression", 2, 2, 2,
         kZrFreeExpr, ref_zr_free, 47, 2214, 86, 5, 12},
        {"cubic 2x2x2, LOG at frac = 0 regression", 2, 2, 2,
         kZrPresentExpr, ref_zr_present, 47, 8836, 262, 5, 38},
    };
    for (const auto& c : cases) run_case(c);
    std::cout << "ALL EQUIVALENCE CHECKS PASSED\n";
    return 0;
}
