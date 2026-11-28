// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

// Randomized differential test: engine vs. exhaustive brute force on random small instances.
//
// Each seed builds a random periodic supercell (random shape, optional c-axis stretch, optional
// second spatial sublattice, a non-spatial mode knob), random species (charges, radii, a signed
// property "m"), an optional forbidden nearest-neighbour pair, and 1-3 gates drawn from
// expression templates covering every VM opcode (DIV across zero, LOG at 0, POW_REAL, trig, ...).
// Thresholds are taken from the sampled value distribution, sometimes exactly at a sampled value,
// so many configurations sit on or near a gate boundary. Site order is shuffled, so the knob and
// sublattices land at arbitrary lex positions.
//
// Brute-force reference values are computed in plain double precision, so configurations within
// kEps of a boundary (or where a denominator is ~0) are "ambiguous": the engine may accept or
// reject them. Everything else must match exactly:
//   strict  = configs clearly satisfying every gate      -> engine MUST return all of them
//   loose   = configs not clearly violating any gate     -> engine MAY return only these
// With symmetry breaking on, every returned config must be lex-canonical, every clearly valid
// orbit must be represented, and every extracted permutation must be a true automorphism.
//
// Usage: test_random_differential [n_seeds=100] [first_seed=1]

#include "mat_sat_cas/engine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace mat_sat_cas;

namespace {

constexpr double kEps = 1e-9;
constexpr double kCubicA = 3.96;
constexpr double kNeighborCut = 4.05;
constexpr std::size_t kMaxStates = 400000;
constexpr std::size_t kMaxSolutions = 20000;

using Config = std::vector<std::size_t>;
using Rng = std::mt19937_64;

int g_seed = 0;

#define CHECK(cond, msg)                                                                     \
    do {                                                                                     \
        if (!(cond)) {                                                                       \
            std::cerr << "CHECK FAILED (seed " << g_seed << "): " << #cond << "\n  " << msg  \
                      << "\n  reproduce: test_random_differential 1 " << g_seed << "\n";     \
            std::exit(1);                                                                    \
        }                                                                                    \
    } while (0)

double uniform(Rng& rng, double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); }
std::size_t pick(Rng& rng, std::size_t n) { return std::uniform_int_distribution<std::size_t>(0, n - 1)(rng); }
bool coin(Rng& rng, double p) { return uniform(rng, 0.0, 1.0) < p; }

std::string num(double x) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", x);
    return std::string("(") + buf + ")";
}

// Per-configuration observables, computed directly from the assignment
struct Obs {
    double mean_B_r = 0, mean_B_m = 0, mean_A_r = 0, tol = 0;
    std::vector<double> frac_B;
    std::vector<double> count_B;
};

struct RefVal {
    double g;          // Gate residual: accept iff g <= 0
    bool ambiguous;    // Reference cannot decide reliably (pole / undefined)
};

// h(obs) is the threshold-free part; the gate is  sign * (h - c) [- tol]  <= 0
struct GateTemplate {
    std::string expr_h;
    std::function<RefVal(const Obs&)> h;
};

struct Gate {
    std::string expr;
    std::function<RefVal(const Obs&)> ref;
};

struct Instance {
    CrystalTopology topo;
    std::size_t sub_b = 0, sub_a = 0, sub_mode = 0;
    bool has_a = false;
    int target_charge = 0;
    bool has_lock = false;
    std::size_t lock_s1 = 0, lock_s2 = 0;
    std::vector<Gate> gates;
    std::string summary;
};

Obs observe(const Instance& in, const Config& cfg) {
    const auto& topo = in.topo;
    const auto& b = topo.sublattices[in.sub_b];
    Obs o;
    o.frac_B.assign(b.species.size(), 0.0);
    o.count_B.assign(b.species.size(), 0.0);
    for (std::size_t site : b.site_indices) {
        const auto& sp = b.species[cfg[site]];
        o.mean_B_r += sp.props.at("r");
        o.mean_B_m += sp.props.at("m");
        o.count_B[cfg[site]] += 1.0;
    }
    const double nb = static_cast<double>(b.site_indices.size());
    o.mean_B_r /= nb;
    o.mean_B_m /= nb;
    for (std::size_t s = 0; s < o.frac_B.size(); ++s) o.frac_B[s] = o.count_B[s] / nb;
    if (in.has_a) {
        const auto& a = topo.sublattices[in.sub_a];
        for (std::size_t site : a.site_indices) o.mean_A_r += a.species[cfg[site]].props.at("r");
        o.mean_A_r /= static_cast<double>(a.site_indices.size());
    }
    const auto& mode = topo.sublattices[in.sub_mode];
    o.tol = mode.species[cfg[mode.site_indices[0]]].props.at("tol");
    return o;
}

std::vector<GateTemplate> make_templates(Rng& rng, const Instance& in) {
    const auto& b = in.topo.sublattices[in.sub_b];
    const std::size_t k = pick(rng, b.species.size());
    const std::string frac_k = "frac_B_" + b.species[k].symbol;
    const std::string count_k = "count_B_" + b.species[k].symbol;
    double r_lo = 1e9, r_hi = -1e9;
    for (const auto& sp : b.species) {
        r_lo = std::min(r_lo, sp.props.at("r"));
        r_hi = std::max(r_hi, sp.props.at("r"));
    }
    const double d_pole = uniform(rng, r_lo, r_hi);  // Denominator can straddle 0
    const double d_shift = uniform(rng, -0.5, 0.5);
    const double d_log = coin(rng, 0.5) ? 0.0 : 0.05; // 0: log hits frac = 0 exactly
    const double exps[] = {0.25, 1.0 / 3.0, 0.5, 1.5, 0.7};
    const std::string exp_strs[] = {"(1/4)", "(1/3)", "(1/2)", "(3/2)", "0.7"};
    const std::size_t e = pick(rng, 5);
    const double p = exps[e];

    std::vector<GateTemplate> t;
    t.push_back({"mean_B_r", [](const Obs& o) { return RefVal{o.mean_B_r, false}; }});
    t.push_back({"(1.38 + 1.40) / (sqrt(2) * (mean_B_r + 1.40))", [](const Obs& o) {
        return RefVal{(1.38 + 1.40) / (std::sqrt(2.0) * (o.mean_B_r + 1.40)), false};
    }});
    t.push_back({frac_k + "^" + exp_strs[e], [k, p](const Obs& o) {
        return RefVal{std::pow(o.frac_B[k], p), false};
    }});
    t.push_back({"log(" + frac_k + " + " + num(d_log) + ")", [k, d_log](const Obs& o) {
        return RefVal{std::log(o.frac_B[k] + d_log), false}; // log(0) = -inf is fine
    }});
    t.push_back({"sin(3*mean_B_m)", [](const Obs& o) { return RefVal{std::sin(3 * o.mean_B_m), false}; }});
    t.push_back({"cos(2*mean_B_m)", [](const Obs& o) { return RefVal{std::cos(2 * o.mean_B_m), false}; }});
    t.push_back({"mean_B_m*mean_B_r", [](const Obs& o) { return RefVal{o.mean_B_m * o.mean_B_r, false}; }});
    t.push_back({"mean_B_m / (mean_B_r - " + num(d_pole) + ")", [d_pole](const Obs& o) {
        const double den = o.mean_B_r - d_pole;
        return RefVal{o.mean_B_m / den, std::abs(den) < 1e-9};
    }});
    t.push_back({"exp(mean_B_m)", [](const Obs& o) { return RefVal{std::exp(o.mean_B_m), false}; }});
    t.push_back({"abs(mean_B_m)", [](const Obs& o) { return RefVal{std::abs(o.mean_B_m), false}; }});
    t.push_back({"(mean_B_m - " + num(d_shift) + ")^2", [d_shift](const Obs& o) {
        const double x = o.mean_B_m - d_shift;
        return RefVal{x * x, false};
    }});
    t.push_back({"(mean_B_m - " + num(d_shift) + ")^3", [d_shift](const Obs& o) {
        const double x = o.mean_B_m - d_shift;
        return RefVal{x * x * x, false};
    }});
    t.push_back({count_k, [k](const Obs& o) { return RefVal{o.count_B[k], false}; }});
    if (in.has_a) {
        t.push_back({"mean_A_r + mean_B_r", [](const Obs& o) { return RefVal{o.mean_A_r + o.mean_B_r, false}; }});
    }
    return t;
}

// Builds topology in canonical order, then shuffles site indices
Instance make_instance(Rng& rng) {
    static const int kShapes[][3] = {
        {2, 1, 1}, {3, 1, 1}, {4, 1, 1}, {5, 1, 1}, {6, 1, 1}, {2, 2, 1},
        {3, 2, 1}, {4, 2, 1}, {2, 2, 2}, {3, 3, 1},
    };
    Instance in;
    while (true) {
        const auto& sh = kShapes[pick(rng, std::size(kShapes))];
        const int n[3] = {sh[0], sh[1], sh[2]};
        const std::size_t n_cells = static_cast<std::size_t>(n[0] * n[1] * n[2]);
        const std::size_t k_b = 2 + pick(rng, 3);
        const bool has_a = coin(rng, 0.3);
        const std::size_t k_mode = 1 + pick(rng, 3);
        double states = std::pow(static_cast<double>(k_b), static_cast<double>(n_cells)) * k_mode;
        if (has_a) states *= std::pow(2.0, static_cast<double>(n_cells));
        if (states > kMaxStates) continue;

        const double c_scale = coin(rng, 0.25) ? 1.08 : 1.0;
        const double cell[3] = {kCubicA, kCubicA, kCubicA * c_scale};

        CrystalTopology topo;
        topo.lattice_matrix = {{{n[0] * cell[0], 0, 0}, {0, n[1] * cell[1], 0}, {0, 0, n[2] * cell[2]}}};

        std::vector<SpeciesDef> b_species;
        for (std::size_t s = 0; s < k_b; ++s) {
            b_species.push_back({"B" + std::to_string(s), static_cast<int>(1 + pick(rng, 5)),
                                 {{"r", uniform(rng, 0.5, 1.0)}, {"m", uniform(rng, -1.0, 1.0)}}});
        }
        std::vector<SpeciesDef> a_species;
        for (std::size_t s = 0; s < 2; ++s) {
            a_species.push_back({"A" + std::to_string(s), static_cast<int>(1 + pick(rng, 3)),
                                 {{"r", uniform(rng, 1.0, 1.5)}}});
        }
        std::vector<SpeciesDef> modes;
        for (std::size_t s = 0; s < k_mode; ++s) {
            modes.push_back({"M" + std::to_string(s), 0, {{"tol", s == 0 ? 0.0 : uniform(rng, 0.0, 0.05)}}});
        }

        // Canonical order: B sites, then A sites, then the knob
        std::vector<WyckoffSite> sites;
        std::vector<std::size_t> b_idx, a_idx;
        for (int ix = 0; ix < n[0]; ++ix)
            for (int iy = 0; iy < n[1]; ++iy)
                for (int iz = 0; iz < n[2]; ++iz) {
                    WyckoffSite s;
                    s.sublattice_id = 0;
                    s.frac_coords = {(ix + 0.5) / n[0], (iy + 0.5) / n[1], (iz + 0.5) / n[2]};
                    b_idx.push_back(sites.size());
                    sites.push_back(s);
                }
        if (has_a) {
            for (int ix = 0; ix < n[0]; ++ix)
                for (int iy = 0; iy < n[1]; ++iy)
                    for (int iz = 0; iz < n[2]; ++iz) {
                        WyckoffSite s;
                        s.sublattice_id = 1;
                        s.frac_coords = {double(ix) / n[0], double(iy) / n[1], double(iz) / n[2]};
                        a_idx.push_back(sites.size());
                        sites.push_back(s);
                    }
        }
        // B-B nearest neighbours under minimum image
        for (std::size_t i : b_idx) {
            for (std::size_t j : b_idx) {
                if (i == j) continue;
                double d2 = 0.0;
                for (int d = 0; d < 3; ++d) {
                    double diff = sites[i].frac_coords[d] - sites[j].frac_coords[d];
                    diff -= std::round(diff);
                    const double cart = diff * n[d] * cell[d];
                    d2 += cart * cart;
                }
                const double dist = std::sqrt(d2);
                if (dist < kNeighborCut) sites[i].neighbors.push_back({j, dist});
            }
        }
        const std::size_t mode_canon = sites.size();
        WyckoffSite ks;
        ks.sublattice_id = has_a ? 2 : 1;
        ks.frac_coords = {0.0, 0.0, 0.0};
        sites.push_back(ks);

        // Shuffle: canonical index c -> new index order[c]
        std::vector<std::size_t> order(sites.size());
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), rng);
        topo.sites.resize(sites.size());
        for (std::size_t c = 0; c < sites.size(); ++c) {
            WyckoffSite s = sites[c];
            for (auto& e : s.neighbors) e.target_site = order[e.target_site];
            topo.sites[order[c]] = s;
        }
        auto remap = [&](const std::vector<std::size_t>& v) {
            std::vector<std::size_t> out;
            for (std::size_t c : v) out.push_back(order[c]);
            return out;
        };

        SublatticeDef sub_b{"B", b_species, remap(b_idx)};
        topo.sublattices.push_back(sub_b);
        in.sub_b = 0;
        if (has_a) {
            topo.sublattices.push_back(SublatticeDef{"A", a_species, remap(a_idx)});
            in.sub_a = 1;
        }
        SublatticeDef sub_mode{"Mode", modes, {order[mode_canon]}};
        sub_mode.is_spatial = false;
        topo.sublattices.push_back(sub_mode);
        in.sub_mode = topo.sublattices.size() - 1;
        in.has_a = has_a;
        in.topo = std::move(topo);

        // Charge target from a random configuration so the charge constraint is satisfiable
        int q = 0;
        for (std::size_t i = 0; i < in.topo.sites.size(); ++i) {
            const auto& sp = in.topo.sublattices[in.topo.sites[i].sublattice_id].species;
            q += sp[pick(rng, sp.size())].formal_charge;
        }
        in.target_charge = q;

        if (coin(rng, 0.6)) {
            in.has_lock = true;
            in.lock_s1 = pick(rng, k_b);
            in.lock_s2 = pick(rng, k_b);
        }

        std::ostringstream os;
        os << n[0] << "x" << n[1] << "x" << n[2] << (c_scale != 1.0 ? " (c stretched)" : "")
           << ", " << k_b << " B species" << (has_a ? ", A sublattice" : "") << ", " << k_mode
           << " modes, charge " << q;
        if (in.has_lock) os << ", lock B" << in.lock_s1 << "-B" << in.lock_s2;
        in.summary = os.str();
        return in;
    }
}

Config random_config(Rng& rng, const Instance& in) {
    Config cfg(in.topo.sites.size());
    for (std::size_t i = 0; i < cfg.size(); ++i) {
        cfg[i] = pick(rng, in.topo.sublattices[in.topo.sites[i].sublattice_id].species.size());
    }
    return cfg;
}

void add_gates(Rng& rng, Instance& in) {
    const auto templates = make_templates(rng, in);
    const std::size_t n_gates = 1 + pick(rng, 3);
    for (std::size_t gi = 0; gi < n_gates; ++gi) {
        const GateTemplate& t = templates[pick(rng, templates.size())];

        // Threshold from the sampled distribution of h; 30% exactly on a sampled value
        std::vector<double> samples;
        for (int k = 0; k < 200; ++k) {
            const RefVal v = t.h(observe(in, random_config(rng, in)));
            if (!v.ambiguous && std::isfinite(v.g)) samples.push_back(v.g);
        }
        if (samples.empty()) samples.push_back(0.0);
        std::sort(samples.begin(), samples.end());
        double c;
        if (coin(rng, 0.3)) {
            c = samples[pick(rng, samples.size())];
        } else {
            const double q = uniform(rng, 0.2, 0.8);
            c = samples[static_cast<std::size_t>(q * (samples.size() - 1))] + uniform(rng, -1e-3, 1e-3);
        }
        const bool upper = coin(rng, 0.5);  // h <= c  or  h >= c
        const bool with_tol = coin(rng, 0.5);

        Gate g;
        g.expr = upper ? ("(" + t.expr_h + ") - " + num(c)) : (num(c) + " - (" + t.expr_h + ")");
        if (with_tol) g.expr += " - mean_Mode_tol";
        const auto h = t.h;
        g.ref = [h, c, upper, with_tol](const Obs& o) {
            RefVal v = h(o);
            v.g = upper ? (v.g - c) : (c - v.g);
            if (with_tol) v.g -= o.tol;
            return v;
        };
        in.gates.push_back(std::move(g));
    }
}

bool ref_discrete_ok(const Instance& in, const Config& cfg) {
    int q = 0;
    for (std::size_t i = 0; i < cfg.size(); ++i) {
        q += in.topo.sublattices[in.topo.sites[i].sublattice_id].species[cfg[i]].formal_charge;
    }
    if (q != in.target_charge) return false;
    if (in.has_lock) {
        for (std::size_t i : in.topo.sublattices[in.sub_b].site_indices) {
            for (const auto& e : in.topo.sites[i].neighbors) {
                const std::size_t a = cfg[i], b = cfg[e.target_site];
                if ((a == in.lock_s1 && b == in.lock_s2) || (a == in.lock_s2 && b == in.lock_s1)) return false;
            }
        }
    }
    return true;
}

void configure(InorganicSatCasEngine& eng, const Instance& in) {
    eng.add_charge_neutrality(in.target_charge);
    if (in.has_lock) {
        const std::string s1 = "B" + std::to_string(in.lock_s1);
        const std::string s2 = "B" + std::to_string(in.lock_s2);
        eng.add_local_pair_lock({"lock", kNeighborCut, [s1, s2](const SpeciesDef& a, const SpeciesDef& b, double) {
            return !((a.symbol == s1 && b.symbol == s2) || (a.symbol == s2 && b.symbol == s1));
        }});
    }
    for (std::size_t g = 0; g < in.gates.size(); ++g) {
        eng.add_symbolic_interval_gate("g" + std::to_string(g), in.gates[g].expr);
    }
}

Config apply_perm(const Config& cfg, const std::vector<std::size_t>& p) {
    Config out(cfg.size());
    for (std::size_t i = 0; i < cfg.size(); ++i) out[i] = cfg[p[i]];
    return out;
}

struct Totals {
    std::size_t instances = 0, skipped = 0, strict = 0, ambiguous_returned = 0, sym_instances = 0;
};

void run_seed(int seed, Totals& tot) {
    g_seed = seed;
    Rng rng(static_cast<uint64_t>(seed) * 0x9E3779B97F4A7C15ULL + 1);
    Instance in = make_instance(rng);
    add_gates(rng, in);
    const auto& topo = in.topo;
    const std::size_t n_sites = topo.sites.size();

    // --- Brute force with three-way classification ---
    std::vector<std::size_t> radix(n_sites);
    for (std::size_t i = 0; i < n_sites; ++i) radix[i] = topo.sublattices[topo.sites[i].sublattice_id].species.size();
    std::set<Config> strict, loose;
    Config cur(n_sites, 0);
    while (true) {
        if (ref_discrete_ok(in, cur)) {
            const Obs o = observe(in, cur);
            bool clearly_ok = true, clearly_bad = false;
            for (const auto& g : in.gates) {
                const RefVal v = g.ref(o);
                if (v.ambiguous || std::isnan(v.g)) { clearly_ok = false; continue; }
                if (v.g > kEps) clearly_bad = true;
                if (!(v.g <= -kEps)) clearly_ok = false;
            }
            if (clearly_ok) strict.insert(cur);
            if (!clearly_bad) loose.insert(cur);
        }
        std::size_t k = 0;
        while (k < n_sites && ++cur[k] == radix[k]) cur[k++] = 0;
        if (k == n_sites) break;
    }
    if (loose.size() > kMaxSolutions) { ++tot.skipped; return; }
    ++tot.instances;
    tot.strict += strict.size();

    auto describe = [&]() {
        std::ostringstream os;
        os << in.summary << "\n  gates:";
        for (const auto& g : in.gates) os << "\n    " << g.expr << " <= 0";
        return os.str();
    };
    auto show = [&](const Config& c) {
        std::ostringstream os;
        os << "config [";
        for (std::size_t i = 0; i < c.size(); ++i) {
            os << (i ? " " : "") << topo.sublattices[topo.sites[i].sublattice_id].species[c[i]].symbol;
        }
        os << "] residuals:";
        const Obs o = observe(in, c);
        for (const auto& g : in.gates) os << " " << g.ref(o).g;
        return os.str();
    };

    // --- A. No symmetry: strict <= engine <= loose ---
    {
        InorganicSatCasEngine eng(topo);
        configure(eng, in);
        const auto sols = eng.solve(loose.size() + 1);
        std::set<Config> got;
        for (const auto& s : sols) got.insert(s.species_per_site);
        CHECK(sols.size() == got.size(), "duplicate solution\n  " << describe());
        // Check over-acceptance first: the solve() cap means extra invalid solutions would
        // otherwise crowd out valid ones and masquerade as unsound pruning
        for (const auto& c : got) {
            if (!loose.contains(c)) {
                CHECK(false, "engine ACCEPTED a clearly invalid configuration\n  "
                             << show(c) << "\n  " << describe());
            }
            if (!strict.contains(c)) ++tot.ambiguous_returned;
        }
        for (const auto& c : strict) {
            if (!got.contains(c)) {
                CHECK(false, "engine REJECTED a clearly valid configuration (unsound pruning)\n  "
                             << show(c) << "\n  " << describe());
            }
        }
    }

    // --- B. Symmetry on ---
    {
        InorganicSatCasEngine eng(topo);
        configure(eng, in);
        eng.enable_space_group_symmetry_breaking(1e-3);
        const auto& perms = eng.symmetry_info()->permutations();
        if (!perms.empty()) ++tot.sym_instances;

        // Every permutation must be a genuine automorphism of the instance
        for (const auto& p : perms) {
            std::vector<bool> seen(n_sites, false);
            for (std::size_t i = 0; i < n_sites; ++i) {
                CHECK(p[i] < n_sites && !seen[p[i]], "permutation is not a bijection\n  " << describe());
                seen[p[i]] = true;
                CHECK(topo.sites[p[i]].sublattice_id == topo.sites[i].sublattice_id,
                      "permutation mixes sublattices\n  " << describe());
                if (!topo.sublattices[topo.sites[i].sublattice_id].is_spatial) {
                    CHECK(p[i] == i, "non-spatial site moved\n  " << describe());
                }
                for (const auto& e : topo.sites[i].neighbors) {
                    const auto& nb = topo.sites[p[i]].neighbors;
                    const bool kept = std::any_of(nb.begin(), nb.end(), [&](const NeighborEdge& f) {
                        return f.target_site == p[e.target_site] && std::abs(f.distance_A - e.distance_A) < 1e-6;
                    });
                    CHECK(kept, "permutation does not preserve the neighbour graph\n  " << describe());
                }
            }
        }

        const auto sols = eng.solve(loose.size() + 1);
        std::set<Config> got;
        for (const auto& s : sols) got.insert(s.species_per_site);
        CHECK(sols.size() == got.size(), "duplicate solution (sym)\n  " << describe());
        for (const auto& c : got) {
            CHECK(loose.contains(c), "sym engine ACCEPTED a clearly invalid configuration\n  " << describe());
            for (const auto& p : perms) {
                CHECK(!(apply_perm(c, p) < c), "returned configuration is not lex-canonical\n  " << describe());
            }
        }
        for (const auto& c : strict) {
            Config best = c;
            for (const auto& p : perms) {
                Config img = apply_perm(c, p);
                if (img < best) best = std::move(img);
            }
            // Gates are symmetric, so the orbit minimum of a clearly valid config is clearly valid
            CHECK(got.contains(best), "symmetry breaking dropped a clearly valid orbit\n  "
                  << show(best) << "\n  " << describe());
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    const int n_seeds = argc > 1 ? std::atoi(argv[1]) : 100;
    const int first = argc > 2 ? std::atoi(argv[2]) : 1;
    Totals tot;
    for (int s = first; s < first + n_seeds; ++s) run_seed(s, tot);
    std::cout << "Random differential: " << tot.instances << " instances passed ("
              << tot.skipped << " skipped as too large), " << tot.sym_instances
              << " with non-trivial symmetry, " << tot.strict << " clearly valid configs checked, "
              << tot.ambiguous_returned << " boundary configs accepted\n";
    CHECK(tot.instances > 0, "no instances ran");
    return 0;
}
