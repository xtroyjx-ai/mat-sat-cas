// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

// Verification on cells too large for brute force (TODO items 4 and 5).
//
// Everything here is checked against references that share no code with the engine:
//   * Group: the space group of an n x n x n simple-cubic B-site cell is generated directly
//     (48 signed axis permutations x n^3 translations) and must equal the engine's spglib-derived
//     permutation set exactly. Catches symmetry-extraction bugs that only appear in big cells.
//   * Burnside: for charge + count constraints, Burnside's lemma over that independent group gives
//     the exact number of symmetry-distinct crystals; the engine's count must match.
//   * Non-orthogonal cells (TODO 5e): the same group and Burnside checks on a 120-degree
//     hexagonal cell (P6/mmm) and a polar, non-symmorphic rhombohedral BiFeO3 cell (R3c, fixed
//     Bi/O sublattices), with the reference group built from International Tables operations by
//     Cartesian position matching, not from spglib.
//   * Vacancies on three sublattices at once (A, B and O of a 2x2x1 perovskite), with a
//     cross-sublattice lock and gate, against brute force, with and without symmetry breaking.
//   * Re-verification: on a harder problem (gates + pair lock), every returned crystal is
//     re-checked in plain arithmetic (charge, lock via geometric adjacency, gates, canonicity under
//     the independent group).

#include "mat_sat_cas/engine.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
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

constexpr double kA = 3.96;
using Config = std::vector<std::size_t>;
using Perm = std::vector<std::size_t>;

// Species: Fe3+ (host), Ti4+ and Mg2+ (charge-compensating pair), Shannon CN6 radii
const std::vector<SpeciesDef> kSpecies = {
    {"Fe3+", 3, {{"r", 0.645}}},
    {"Ti4+", 4, {{"r", 0.605}}},
    {"Mg2+", 2, {{"r", 0.720}}},
};
constexpr std::size_t kTi = 1, kMg = 2;

std::size_t site_index(int n, int i, int j, int k) { return static_cast<std::size_t>((i * n + j) * n + k); }

// n^3 B sites at ((i+1/2)/n, ...) plus one non-spatial 2-mode knob as the last site
CrystalTopology make_cubic(int n) {
    CrystalTopology topo;
    topo.lattice_matrix = {{{n * kA, 0, 0}, {0, n * kA, 0}, {0, 0, n * kA}}};
    std::vector<std::size_t> b_idx;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                WyckoffSite s;
                s.sublattice_id = 0;
                s.frac_coords = {(i + 0.5) / n, (j + 0.5) / n, (k + 0.5) / n};
                b_idx.push_back(topo.sites.size());
                topo.sites.push_back(s);
            }
    // Nearest neighbours: +-1 along each axis (periodic)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                auto& nb = topo.sites[site_index(n, i, j, k)].neighbors;
                const int d[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
                for (const auto& v : d) {
                    nb.push_back({site_index(n, (i + v[0] + n) % n, (j + v[1] + n) % n, (k + v[2] + n) % n), kA});
                }
            }
    WyckoffSite knob;
    knob.sublattice_id = 1;
    knob.frac_coords = {0, 0, 0};
    const std::size_t knob_idx = topo.sites.size();
    topo.sites.push_back(knob);
    SublatticeDef sub_b{"B", kSpecies, b_idx};
    SublatticeDef sub_k{"Mode", {{"M0", 0, {{"tol", 0.0}}}, {"M1", 0, {{"tol", 0.004}}}}, {knob_idx}};
    sub_k.is_spatial = false;
    topo.sublattices = {sub_b, sub_k};
    return topo;
}

// Independent space group of the n x n x n grid: x_k -> s_k * x_{sigma(k)} + t_k (mod n), where a
// sign flip maps index i -> n-1-i (sites sit at half-integer positions). Knob fixed.
std::vector<Perm> cubic_group(int n) {
    const std::size_t n_sites = static_cast<std::size_t>(n * n * n) + 1;
    std::set<Perm> out;
    std::array<int, 3> sigma = {0, 1, 2};
    do {
        for (int signs = 0; signs < 8; ++signs)
            for (int tx = 0; tx < n; ++tx)
                for (int ty = 0; ty < n; ++ty)
                    for (int tz = 0; tz < n; ++tz) {
                        const int t[3] = {tx, ty, tz};
                        Perm p(n_sites);
                        for (int i = 0; i < n; ++i)
                            for (int j = 0; j < n; ++j)
                                for (int k = 0; k < n; ++k) {
                                    const int x[3] = {i, j, k};
                                    int y[3];
                                    for (int a = 0; a < 3; ++a) {
                                        int v = x[sigma[a]];
                                        if (signs >> a & 1) v = n - 1 - v;
                                        y[a] = (v + t[a]) % n;
                                    }
                                    p[site_index(n, i, j, k)] = site_index(n, y[0], y[1], y[2]);
                                }
                        p[n_sites - 1] = n_sites - 1;
                        out.insert(p);
                    }
    } while (std::next_permutation(sigma.begin(), sigma.end()));
    return {out.begin(), out.end()};
}

// Cycle lengths of a permutation restricted to the B sites
std::vector<std::size_t> b_cycles(const Perm& p, std::size_t n_b) {
    std::vector<bool> seen(n_b, false);
    std::vector<std::size_t> lens;
    for (std::size_t s = 0; s < n_b; ++s) {
        if (seen[s]) continue;
        std::size_t len = 0;
        for (std::size_t x = s; !seen[x]; x = p[x]) { seen[x] = true; ++len; }
        lens.push_back(len);
    }
    return lens;
}

// Burnside: number of orbits of B-site assignments (B sites are the first n_b sites, every
// operation maps them among themselves) with #Ti == #Mg <= max_pairs (charge neutral at mean +3),
// times the modes of a knob that every operation fixes
long long burnside_orbits(const std::vector<Perm>& group, std::size_t n_b, int max_pairs, int knob_modes = 2) {
    long long total = 0;
    for (const auto& g : group) {
        // dp[ti][mg]: colourings of the cycles seen so far, constant on each cycle
        std::vector<std::vector<long long>> dp(max_pairs + 1, std::vector<long long>(max_pairs + 1, 0));
        dp[0][0] = 1;
        for (std::size_t len : b_cycles(g, n_b)) {
            auto next = dp;  // cycle coloured Fe: counts unchanged
            for (int ti = 0; ti <= max_pairs; ++ti)
                for (int mg = 0; mg <= max_pairs; ++mg) {
                    if (!dp[ti][mg]) continue;
                    if (ti + static_cast<int>(len) <= max_pairs) next[ti + len][mg] += dp[ti][mg];
                    if (mg + static_cast<int>(len) <= max_pairs) next[ti][mg + len] += dp[ti][mg];
                }
            dp = std::move(next);
        }
        for (int k = 0; k <= max_pairs; ++k) total += dp[k][k];
    }
    CHECK(total % static_cast<long long>(group.size()) == 0, "Burnside sum not divisible by |G|");
    return knob_modes * total / static_cast<long long>(group.size());
}

Config apply(const Config& c, const Perm& p) {
    Config out(c.size());
    for (std::size_t i = 0; i < c.size(); ++i) out[i] = c[p[i]];
    return out;
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

void check_group(int n, const InorganicSatCasEngine& eng, const std::vector<Perm>& group) {
    const auto& perms = eng.symmetry_info()->permutations();
    std::set<Perm> engine_set(perms.begin(), perms.end());
    std::set<Perm> ref(group.begin(), group.end());
    Perm id(group[0].size());
    std::iota(id.begin(), id.end(), 0);
    ref.erase(id);
    std::cout << "  group: engine " << engine_set.size() << " non-identity perms, independent "
              << ref.size() << " (48 x " << n * n * n << " - 1)\n";
    CHECK(engine_set == ref, "engine permutation set differs from the independent cubic group");
}

// --- Item 5: Burnside count must equal engine count ---
void burnside_case(int n, int max_pairs) {
    std::cout << "Burnside " << n << "x" << n << "x" << n << ", #Ti == #Mg <= " << max_pairs << "\n";
    const CrystalTopology topo = make_cubic(n);
    const std::size_t n_b = static_cast<std::size_t>(n * n * n);
    const auto group = cubic_group(n);
    const long long expected = burnside_orbits(group, n_b, max_pairs);

    const auto t0 = std::chrono::steady_clock::now();
    InorganicSatCasEngine eng(topo);
    eng.add_charge_neutrality(static_cast<int>(3 * n_b));
    eng.add_symbolic_interval_gate("pair_cap", "count_B_Mg2_p - " + std::to_string(max_pairs));
    eng.enable_space_group_symmetry_breaking(1e-3);
    check_group(n, eng, group);
    const auto sols = eng.solve(static_cast<std::size_t>(expected) + 1);

    std::set<Config> distinct;
    for (const auto& s : sols) distinct.insert(s.species_per_site);
    std::cout << "  orbits: engine " << sols.size() << ", Burnside " << expected << "  ("
              << seconds_since(t0) << " s)\n";
    CHECK(distinct.size() == sols.size(), "duplicate solutions");
    CHECK(static_cast<long long>(sols.size()) == expected, "engine orbit count != Burnside count");
    // Each must be the lex-min of its orbit under the independent group
    for (const auto& c : distinct)
        for (const auto& g : group) CHECK(!(apply(c, g) < c), "returned crystal is not lex-canonical");
}

// --- Item 5e: non-orthogonal cells and multi-sublattice vacancies ---

using Vec3 = std::array<double, 3>;
using Mat3 = std::array<Vec3, 3>;  // m[row][col]

Vec3 mul(const Mat3& m, const Vec3& v) {
    Vec3 r{};
    for (int i = 0; i < 3; ++i) r[i] = m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2];
    return r;
}
Mat3 mul(const Mat3& a, const Mat3& b) {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
    return r;
}
Mat3 inverse(const Mat3& m) {
    const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
                       m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
                       m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const int i1 = (j + 1) % 3, i2 = (j + 2) % 3, j1 = (i + 1) % 3, j2 = (i + 2) % 3;
            r[i][j] = (m[i1][j1] * m[i2][j2] - m[i1][j2] * m[i2][j1]) / det;
        }
    return r;
}
Mat3 transpose(const Mat3& m) {
    Mat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[i][j] = m[j][i];
    return r;
}
double wrap01(double x) {
    double w = x - std::floor(x);
    return (w > 1.0 - 1e-9) ? 0.0 : w;
}

// x' = W x + w in fractional coordinates of a reference cell (e.g. the conventional hexagonal
// cell of International Tables)
struct AffineOp {
    Mat3 W;
    Vec3 w;
};

// Site permutations induced on `topo` by every op composed with every translation (both in
// fractional coordinates of the reference cell whose lattice vectors are the columns of `ref`).
// Images are matched by position modulo the supercell and must land on the same sublattice.
std::vector<Perm> induced_group(const CrystalTopology& topo, const Mat3& ref, const std::vector<AffineOp>& ops,
                                const std::vector<Vec3>& translations) {
    const Mat3 cell = transpose(topo.lattice_matrix);   // Columns = supercell lattice vectors
    const Mat3 to_cell = mul(inverse(cell), ref);      // Reference fractional -> supercell fractional
    const Mat3 to_ref = inverse(to_cell);
    const std::size_t n = topo.sites.size();
    std::set<Perm> out;
    for (const auto& op : ops)
        for (const auto& t : translations) {
            Perm p(n);
            for (std::size_t i = 0; i < n; ++i) {
                const Vec3 x = mul(to_ref, topo.sites[i].frac_coords);
                Vec3 y = mul(op.W, x);
                for (int a = 0; a < 3; ++a) y[a] += op.w[a] + t[a];
                const Vec3 f = mul(to_cell, y);
                std::size_t found = n;
                for (std::size_t j = 0; j < n && found == n; ++j) {
                    if (topo.sites[j].sublattice_id != topo.sites[i].sublattice_id) continue;
                    bool same = true;
                    for (int a = 0; a < 3; ++a) {
                        const double d = f[a] - topo.sites[j].frac_coords[a];
                        same = same && std::abs(d - std::round(d)) < 1e-6;
                    }
                    if (same) found = j;
                }
                CHECK(found < n, "operation does not map site " << i << " onto a site of its sublattice");
                p[i] = found;
            }
            out.insert(p);
        }
    return {out.begin(), out.end()};
}

// Closure of a set of integer point operations (no translations)
std::vector<AffineOp> point_group_closure(const std::vector<Mat3>& generators) {
    std::vector<Mat3> group = {Mat3{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};
    for (std::size_t k = 0; k < group.size(); ++k)
        for (const auto& g : generators) {
            const Mat3 m = mul(group[k], g);
            if (std::find(group.begin(), group.end(), m) == group.end()) group.push_back(m);
        }
    std::vector<AffineOp> ops;
    for (const auto& m : group) ops.push_back({m, {0, 0, 0}});
    return ops;
}

void check_group_named(const std::string& what, const InorganicSatCasEngine& eng, const std::vector<Perm>& group,
                       int expected_sg) {
    const auto& perms = eng.symmetry_info()->permutations();
    std::set<Perm> engine_set(perms.begin(), perms.end());
    std::set<Perm> ref(group.begin(), group.end());
    Perm id(group[0].size());
    std::iota(id.begin(), id.end(), 0);
    ref.erase(id);
    const int sg = eng.symmetry_info()->spacegroup_number();
    std::cout << "  group: spglib #" << sg << " with " << engine_set.size() << " non-identity perms, "
              << what << " " << ref.size() << "\n";
    CHECK(sg == expected_sg, "space group " << sg << ", expected " << expected_sg);
    CHECK(engine_set == ref, "engine permutation set differs from the independent group");
}

// Engine orbit count on the B sites (first n_b) must equal Burnside over the independent group
void burnside_on(const std::string& name, const CrystalTopology& topo, const std::vector<Perm>& group,
                 std::size_t n_b, int max_pairs, int target_charge, int expected_sg) {
    std::cout << "Burnside " << name << ", #Ti == #Mg <= " << max_pairs << "\n";
    const long long expected = burnside_orbits(group, n_b, max_pairs, 1);
    const auto t0 = std::chrono::steady_clock::now();
    InorganicSatCasEngine eng(topo);
    eng.add_charge_neutrality(target_charge);
    eng.add_symbolic_interval_gate("pair_cap", "count_B_Mg2_p - " + std::to_string(max_pairs));
    eng.enable_space_group_symmetry_breaking(1e-3);
    check_group_named("independent", eng, group, expected_sg);
    const auto sols = eng.solve(static_cast<std::size_t>(expected) + 1);
    std::set<Config> distinct;
    for (const auto& s : sols) distinct.insert(s.species_per_site);
    std::cout << "  orbits: engine " << sols.size() << ", Burnside " << expected << "  (" << seconds_since(t0)
              << " s)\n";
    CHECK(distinct.size() == sols.size(), "duplicate solutions");
    CHECK(static_cast<long long>(sols.size()) == expected, "engine orbit count != Burnside count");
    for (const auto& c : distinct)
        for (const auto& g : group) CHECK(!(apply(c, g) < c), "returned crystal is not lex-canonical");
}

// Simple hexagonal lattice (a = 3.0, c = 4.1, gamma = 120 deg), n x n x m supercell: P6/mmm
void hexagonal_case(int n, int m, int max_pairs) {
    constexpr double a = 3.0, c = 4.1;
    const double s3 = std::sqrt(3.0);
    CrystalTopology topo;
    topo.lattice_matrix = {{{n * a, 0, 0}, {-n * a / 2, n * a * s3 / 2, 0}, {0, 0, m * c}}};
    std::vector<std::size_t> idx;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < m; ++k) {
                WyckoffSite s;
                s.sublattice_id = 0;
                s.frac_coords = {double(i) / n, double(j) / n, double(k) / m};
                idx.push_back(topo.sites.size());
                topo.sites.push_back(s);
            }
    topo.sublattices = {SublatticeDef{"B", kSpecies, idx}};
    const Mat3 ref = {{{a, -a / 2, 0}, {0, a * s3 / 2, 0}, {0, 0, c}}};  // Columns: primitive a1, a2, a3
    // 6/mmm in hexagonal fractional coordinates: 6+ (x-y, x, z), mirror (y, x, z), mirror z, inversion
    const auto ops = point_group_closure({Mat3{{{1, -1, 0}, {1, 0, 0}, {0, 0, 1}}},
                                          Mat3{{{0, 1, 0}, {1, 0, 0}, {0, 0, 1}}},
                                          Mat3{{{1, 0, 0}, {0, 1, 0}, {0, 0, -1}}},
                                          Mat3{{{-1, 0, 0}, {0, -1, 0}, {0, 0, -1}}}});
    CHECK(ops.size() == 24, "6/mmm closure has " << ops.size() << " operations");
    std::vector<Vec3> tr;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < m; ++k) tr.push_back({double(i), double(j), double(k)});
    const auto group = induced_group(topo, ref, ops, tr);
    CHECK(group.size() == 24 * tr.size(), "independent P6/mmm group has " << group.size() << " distinct perms");
    burnside_on("hexagonal " + std::to_string(n) + "x" + std::to_string(n) + "x" + std::to_string(m) +
                    " (gamma = 120 deg)", topo, group, idx.size(), max_pairs, static_cast<int>(3 * idx.size()), 191);
}

// BiFeO3, R3c (No. 161), Kubel & Schmid (1990) coordinates; 2x2x2 supercell of the primitive
// rhombohedral cell (alpha ~ 59.35 deg): 16 Fe (searched), 16 Bi and 48 O (fixed)
void r3c_case(int max_pairs) {
    constexpr double A = 5.57874, C = 13.8688;
    const double s3 = std::sqrt(3.0);
    const Mat3 hex = {{{A, -A / 2, 0}, {0, A * s3 / 2, 0}, {0, 0, C}}};  // Columns: a, b, c
    // International Tables, R3c hexagonal axes: the six coset representatives (the R-centring
    // translations are lattice vectors of the primitive cell)
    const std::vector<AffineOp> ops = {
        {{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {0, 0, 0}},      // x, y, z
        {{{{0, -1, 0}, {1, -1, 0}, {0, 0, 1}}}, {0, 0, 0}},    // -y, x-y, z
        {{{{-1, 1, 0}, {-1, 0, 0}, {0, 0, 1}}}, {0, 0, 0}},    // -x+y, -x, z
        {{{{0, -1, 0}, {-1, 0, 0}, {0, 0, 1}}}, {0, 0, 0.5}},  // -y, -x, z+1/2
        {{{{-1, 1, 0}, {0, 1, 0}, {0, 0, 1}}}, {0, 0, 0.5}},   // -x+y, y, z+1/2
        {{{{1, 0, 0}, {1, -1, 0}, {0, 0, 1}}}, {0, 0, 0.5}},   // x, x-y, z+1/2
    };
    const std::vector<Vec3> centring = {{0, 0, 0}, {2.0 / 3, 1.0 / 3, 1.0 / 3}, {1.0 / 3, 2.0 / 3, 2.0 / 3}};
    const Vec3 p[3] = {{2.0 / 3, 1.0 / 3, 1.0 / 3}, {-1.0 / 3, 1.0 / 3, 1.0 / 3}, {-1.0 / 3, -2.0 / 3, 1.0 / 3}};
    // Supercell lattice vectors 2 p_i, Cartesian rows
    Mat3 super_hex{};  // Columns: 2 p_i in hexagonal fractional coordinates
    for (int i = 0; i < 3; ++i)
        for (int a = 0; a < 3; ++a) super_hex[a][i] = 2 * p[i][a];
    const Mat3 super_cart = mul(hex, super_hex);
    const Mat3 hex_to_super = inverse(super_hex);

    // Wyckoff representatives: Fe first so the searched sublattice is sites 0..15
    const std::vector<std::pair<std::size_t, Vec3>> reps = {
        {0, {0, 0, 0.22077}}, {1, {0, 0, 0}}, {2, {0.4428, 0.0187, 0.9520}}};
    CrystalTopology topo;
    topo.lattice_matrix = transpose(super_cart);
    std::vector<std::vector<std::size_t>> idx(3);
    for (const auto& [sub, x0] : reps) {
        std::vector<Vec3> placed;
        for (const auto& op : ops)
            for (const auto& cen : centring)
                for (int t = 0; t < 8; ++t) {
                    Vec3 y = mul(op.W, x0);
                    for (int a = 0; a < 3; ++a)
                        y[a] += op.w[a] + cen[a] + (t & 1) * p[0][a] + (t >> 1 & 1) * p[1][a] + (t >> 2 & 1) * p[2][a];
                    Vec3 f = mul(hex_to_super, y);
                    for (auto& v : f) v = wrap01(v);
                    const bool dup = std::any_of(placed.begin(), placed.end(), [&](const Vec3& q) {
                        bool same = true;
                        for (int a = 0; a < 3; ++a) {
                            const double d = f[a] - q[a];
                            same = same && std::abs(d - std::round(d)) < 1e-6;
                        }
                        return same;
                    });
                    if (dup) continue;
                    placed.push_back(f);
                    WyckoffSite s;
                    s.sublattice_id = sub;
                    s.frac_coords = f;
                    idx[sub].push_back(topo.sites.size());
                    topo.sites.push_back(s);
                }
    }
    CHECK(idx[0].size() == 16 && idx[1].size() == 16 && idx[2].size() == 48,
          "R3c 2x2x2 cell has " << idx[0].size() << " Fe, " << idx[1].size() << " Bi, " << idx[2].size() << " O");
    topo.sublattices = {SublatticeDef{"B", kSpecies, idx[0]},
                        SublatticeDef{"Bi", {{"Bi3+", 3, {}}}, idx[1]},
                        SublatticeDef{"O", {{"O2-", -2, {}}}, idx[2]}};
    std::vector<Vec3> tr;
    for (int t = 0; t < 8; ++t) {
        Vec3 v{};
        for (int a = 0; a < 3; ++a) v[a] = (t & 1) * p[0][a] + (t >> 1 & 1) * p[1][a] + (t >> 2 & 1) * p[2][a];
        tr.push_back(v);
    }
    const auto group = induced_group(topo, hex, ops, tr);
    CHECK(group.size() == 48, "independent R3c group has " << group.size() << " distinct perms (6 x 8 expected)");
    burnside_on("R3c BiFeO3 2x2x2 rhombohedral (fixed Bi/O)", topo, group, 16, max_pairs, 0, 161);
}

// 2x2x1 cubic perovskite (a = 3.96): A = Bi3+/Sr2+/Vac, B = Fe3+/Ti4+/Vac, O = O2-/Vac, all
// searched at once. Charge neutral; at most one cation vacancy over A and B together (a
// cross-sublattice gate); at most two O vacancies; no B vacancy next to an O vacancy (a
// cross-sublattice lock). Brute force over all 3^4 * 3^4 * 2^12 assignments.
void vacancy_case() {
    std::cout << "Vacancies on A, B and O at once (2x2x1 perovskite) vs brute force\n";
    constexpr double a = 3.96;
    CrystalTopology topo;
    topo.lattice_matrix = {{{2 * a, 0, 0}, {0, 2 * a, 0}, {0, 0, a}}};
    // Positions in unit-cell fractions; supercell fraction = (x/2, y/2, z)
    const Vec3 a_pos = {0, 0, 0}, b_pos = {0.5, 0.5, 0.5};
    const Vec3 o_pos[3] = {{0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};
    std::vector<std::size_t> ia, ib, io;
    const auto add_site = [&](std::size_t sub, const Vec3& u, int cx, int cy, std::vector<std::size_t>& list) {
        WyckoffSite s;
        s.sublattice_id = sub;
        s.frac_coords = {(u[0] + cx) / 2, (u[1] + cy) / 2, u[2]};
        list.push_back(topo.sites.size());
        topo.sites.push_back(s);
    };
    for (int cx = 0; cx < 2; ++cx)
        for (int cy = 0; cy < 2; ++cy) add_site(0, a_pos, cx, cy, ia);
    for (int cx = 0; cx < 2; ++cx)
        for (int cy = 0; cy < 2; ++cy) add_site(1, b_pos, cx, cy, ib);
    for (int cx = 0; cx < 2; ++cx)
        for (int cy = 0; cy < 2; ++cy)
            for (const auto& o : o_pos) add_site(2, o, cx, cy, io);
    const std::size_t n = topo.sites.size();
    // Minimum-image distance (orthogonal cell)
    const auto dist = [&](std::size_t i, std::size_t j) {
        double d2 = 0;
        for (int k = 0; k < 3; ++k) {
            double d = topo.sites[i].frac_coords[k] - topo.sites[j].frac_coords[k];
            d -= std::round(d);
            d *= topo.lattice_matrix[k][k];
            d2 += d * d;
        }
        return std::sqrt(d2);
    };
    // B-O bonds (a/2) as neighbour edges; along the period-1 c axis both apical O are one site
    for (std::size_t b : ib)
        for (std::size_t o : io)
            if (std::abs(dist(b, o) - a / 2) < 1e-6) {
                topo.sites[b].neighbors.push_back({o, a / 2});
                topo.sites[o].neighbors.push_back({b, a / 2});
            }
    const std::vector<SpeciesDef> sa = {{"Bi3+", 3, {}}, {"Sr2+", 2, {}}, {"Vac", 0, {}}};
    const std::vector<SpeciesDef> sb = {{"Fe3+", 3, {}}, {"Ti4+", 4, {}}, {"Vac", 0, {}}};
    const std::vector<SpeciesDef> so = {{"O2-", -2, {}}, {"Vac", 0, {}}};
    topo.sublattices = {SublatticeDef{"A", sa, ia}, SublatticeDef{"B", sb, ib}, SublatticeDef{"O", so, io}};

    // Brute force; the lock uses geometric distance, not the neighbour lists
    std::vector<std::vector<std::size_t>> b_o_adj(ib.size());
    for (std::size_t k = 0; k < ib.size(); ++k)
        for (std::size_t m = 0; m < io.size(); ++m)
            if (dist(ib[k], io[m]) < 2.0) b_o_adj[k].push_back(m);
    std::set<Config> brute;
    Config cfg(n);
    for (int ca = 0; ca < 81; ++ca)
        for (int cb = 0; cb < 81; ++cb) {
            int q = 0, cation_vac = 0;
            for (int k = 0, x = ca; k < 4; ++k, x /= 3) {
                cfg[ia[k]] = x % 3;
                q += sa[x % 3].formal_charge;
                cation_vac += (x % 3 == 2);
            }
            for (int k = 0, x = cb; k < 4; ++k, x /= 3) {
                cfg[ib[k]] = x % 3;
                q += sb[x % 3].formal_charge;
                cation_vac += (x % 3 == 2);
            }
            if (cation_vac > 1) continue;
            for (unsigned vac = 0; vac < (1u << 12); ++vac) {
                const int n_vac = std::popcount(vac);
                if (n_vac > 2 || q - 2 * (12 - n_vac) != 0) continue;
                bool ok = true;
                for (std::size_t k = 0; k < ib.size() && ok; ++k)
                    if (cfg[ib[k]] == 2)
                        for (std::size_t m : b_o_adj[k]) ok = ok && !(vac >> m & 1);
                if (!ok) continue;
                for (std::size_t m = 0; m < 12; ++m) cfg[io[m]] = vac >> m & 1;
                brute.insert(cfg);
            }
        }
    CHECK(!brute.empty(), "vacancy brute force is empty; test is vacuous");
    std::size_t with_all_three = 0;
    for (const auto& c : brute) {
        bool va = false, vb = false, vo = false;
        for (std::size_t i : ia) va = va || c[i] == 2;
        for (std::size_t i : ib) vb = vb || c[i] == 2;
        for (std::size_t i : io) vo = vo || c[i] == 1;
        with_all_three += (va || vb) && vo;
    }
    CHECK(with_all_three > 0, "no brute-force crystal has cation and oxygen vacancies together");

    const auto configure = [&](InorganicSatCasEngine& eng) {
        eng.add_charge_neutrality(0);
        eng.add_symbolic_interval_gate("cation_vac", "count_A_Vac + count_B_Vac - 1");
        eng.add_symbolic_interval_gate("o_vac", "count_O_Vac - 2");
        eng.add_local_pair_lock({"no_B_vac_next_to_O_vac", 2.0, [](const SpeciesDef& x, const SpeciesDef& y, double) {
            return !(x.symbol == "Vac" && y.symbol == "Vac");
        }});
    };
    InorganicSatCasEngine plain(topo);
    configure(plain);
    std::set<Config> got;
    for (const auto& s : plain.solve(brute.size() + 1)) got.insert(s.species_per_site);
    std::cout << "  no symmetry: engine " << got.size() << ", brute force " << brute.size() << " ("
              << with_all_three << " with cation and O vacancies together)\n";
    CHECK(got == brute, "engine set differs from brute force");

    // With symmetry: 4/mmm about the A site (signed axis permutations keeping c) x 4 cell translations
    std::vector<Mat3> gens = {Mat3{{{0, 1, 0}, {1, 0, 0}, {0, 0, 1}}}, Mat3{{{-1, 0, 0}, {0, 1, 0}, {0, 0, 1}}},
                              Mat3{{{1, 0, 0}, {0, -1, 0}, {0, 0, 1}}}, Mat3{{{1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}};
    const auto ops = point_group_closure(gens);
    CHECK(ops.size() == 16, "4/mmm closure has " << ops.size() << " operations");
    const Mat3 unit = {{{a, 0, 0}, {0, a, 0}, {0, 0, a}}};
    const auto group = induced_group(topo, unit, ops, {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}});
    std::set<Config> canon;
    for (const auto& c : brute) {
        Config best = c;
        for (const auto& g : group) best = std::min(best, apply(c, g));
        canon.insert(best);
    }
    InorganicSatCasEngine sym(topo);
    configure(sym);
    sym.enable_space_group_symmetry_breaking(1e-3);
    // spglib reports Pm-3m (221), the group of the underlying cubic perovskite; only the 4/mmm
    // part maps the 2x2x1 supercell onto itself. The z mirror acts trivially (period-1 axis)
    check_group_named("independent 4/mmm x 4", sym, group, 221);
    const auto sols = sym.solve(brute.size() + 1);
    std::set<Config> sym_got;
    for (const auto& s : sols) sym_got.insert(s.species_per_site);
    std::cout << "  symmetry: engine " << sols.size() << ", orbits of the brute-force set " << canon.size() << "\n";
    CHECK(sym_got.size() == sols.size(), "duplicate solutions");
    CHECK(sym_got == canon, "engine representatives differ from the lex-min orbit representatives");
}

// --- Item 4: independent re-verification of every solution on a harder problem ---
void reverify_case(int n, std::size_t max_solutions) {
    std::cout << "Re-verification " << n << "x" << n << "x" << n << " (gates + pair lock), up to "
              << max_solutions << " solutions\n";
    const CrystalTopology topo = make_cubic(n);
    const std::size_t n_b = static_cast<std::size_t>(n * n * n);
    const auto group = cubic_group(n);

    const char* t_expr = "(1.17 + 1.40) / (sqrt(2) * (mean_B_r + 1.40))";
    const auto t0 = std::chrono::steady_clock::now();
    InorganicSatCasEngine eng(topo);
    eng.add_charge_neutrality(static_cast<int>(3 * n_b));
    eng.add_local_pair_lock({"no_adj_Ti_Mg", 4.0, [](const SpeciesDef& a, const SpeciesDef& b, double) {
        return !((a.symbol == "Ti4+" && b.symbol == "Mg2+") || (a.symbol == "Mg2+" && b.symbol == "Ti4+"));
    }});
    eng.add_symbolic_interval_gate("goldschmidt_lo", std::string("0.8875 - mean_Mode_tol - ") + t_expr);
    eng.add_symbolic_interval_gate("dopant_cap", "frac_B_Mg2_p^(1/2) - 0.4");
    eng.add_symbolic_interval_gate("some_ti", "-4 - log(frac_B_Ti4_p)");
    eng.enable_space_group_symmetry_breaking(1e-3);
    check_group(n, eng, group);
    const auto sols = eng.solve(max_solutions);
    std::cout << "  " << sols.size() << " solutions (" << seconds_since(t0) << " s)\n";
    CHECK(!sols.empty(), "no solutions; test problem is vacuous");

    std::set<Config> distinct;
    for (const auto& s : sols) {
        const Config& c = s.species_per_site;
        distinct.insert(c);
        int q = 0;
        double r_sum = 0;
        std::size_t n_ti = 0, n_mg = 0;
        for (std::size_t i = 0; i < n_b; ++i) {
            q += kSpecies[c[i]].formal_charge;
            r_sum += kSpecies[c[i]].props.at("r");
            n_ti += (c[i] == kTi);
            n_mg += (c[i] == kMg);
        }
        CHECK(q == static_cast<int>(3 * n_b), "charge not neutral");
        // Pair lock via geometry: sites whose grid indices differ by +-1 (mod n) along one axis
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    const std::size_t a = site_index(n, i, j, k);
                    const std::size_t nbs[3] = {site_index(n, (i + 1) % n, j, k), site_index(n, i, (j + 1) % n, k),
                                                site_index(n, i, j, (k + 1) % n)};
                    for (std::size_t b : nbs) {
                        const bool bad = (c[a] == kTi && c[b] == kMg) || (c[a] == kMg && c[b] == kTi);
                        CHECK(!bad, "adjacent Ti-Mg pair");
                    }
                }
        const double tol = (c[n_b] == 0) ? 0.0 : 0.004;
        const double t = (1.17 + 1.40) / (std::sqrt(2.0) * (r_sum / n_b + 1.40));
        CHECK(0.8875 - tol - t <= 1e-9, "Goldschmidt gate violated: t = " << t);
        CHECK(std::sqrt(static_cast<double>(n_mg) / n_b) - 0.4 <= 1e-9, "dopant cap violated");
        CHECK(n_ti > 0 && -4.0 - std::log(static_cast<double>(n_ti) / n_b) <= 1e-9, "Ti presence gate violated");
        for (const auto& g : group) CHECK(!(apply(c, g) < c), "returned crystal is not lex-canonical");
    }
    CHECK(distinct.size() == sols.size(), "duplicate solutions");
    std::cout << "  all " << sols.size() << " re-verified\n";
}

} // namespace

// Usage: test_large_cells                     (default suite)
//        test_large_cells burnside N PAIRS
//        test_large_cells reverify N MAX_SOLUTIONS
//        test_large_cells hexagonal | r3c | vacancy
int main(int argc, char** argv) {
    std::cout << std::unitbuf;  // Progress visible even when piped
    if (argc == 2) {
        const std::string mode = argv[1];
        if (mode == "hexagonal") hexagonal_case(3, 3, 3);
        else if (mode == "r3c") r3c_case(3);
        else if (mode == "vacancy") vacancy_case();
        else { std::cerr << "unknown mode " << mode << "\n"; return 2; }
        return 0;
    }
    if (argc == 4) {
        const std::string mode = argv[1];
        const int n = std::atoi(argv[2]);
        const int k = std::atoi(argv[3]);
        if (mode == "burnside") burnside_case(n, k);
        else if (mode == "reverify") reverify_case(n, static_cast<std::size_t>(k));
        else { std::cerr << "unknown mode " << mode << "\n"; return 2; }
        return 0;
    }
    burnside_case(3, 2);
    burnside_case(4, 2);
    hexagonal_case(3, 3, 3);  // m = 2 would make the z mirror act trivially
    r3c_case(3);
    vacancy_case();
    reverify_case(4, 300);
    std::cout << "ALL LARGE-CELL CHECKS PASSED\n";
    return 0;
}
