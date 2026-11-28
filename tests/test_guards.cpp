// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

// Tests for the engine's misuse guards: constraints that would make symmetry breaking unsound,
// and malformed oracle conflict clauses, must be reported loudly instead of silently pruning.

#include "mat_sat_cas/engine.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace mat_sat_cas;

namespace {

int g_failures = 0;

// Removes the bond between site 0 and its first listed neighbour in BOTH directions, so only site 0
// loses a bond: the bond graph itself is no longer symmetric
void drop_bond_at_site0(CrystalTopology& topo) {
    const std::size_t j = topo.sites[0].neighbors.front().target_site;
    auto& a = topo.sites[0].neighbors;
    a.erase(a.begin());
    auto& b = topo.sites[j].neighbors;
    b.erase(std::remove_if(b.begin(), b.end(), [](const NeighborEdge& e) { return e.target_site == 0; }), b.end());
}

// Keeps each bond only in the neighbour list of its HIGHER-index site (one-sided edges)
void keep_lower_neighbours_only(CrystalTopology& topo) {
    for (std::size_t i = 0; i < topo.sites.size(); ++i) {
        auto& nb = topo.sites[i].neighbors;
        nb.erase(std::remove_if(nb.begin(), nb.end(), [i](const NeighborEdge& e) { return e.target_site > i; }), nb.end());
    }
}

void report(bool ok, const std::string& what, const std::string& detail = "") {
    std::cout << (ok ? "  ok   " : "  FAIL ") << what << (detail.empty() ? "" : "\n         " + detail) << "\n";
    if (!ok) ++g_failures;
}

// 2x2x2 cubic B-site cell (Fe3+/Ti4+/Mg2+/Zr4+) plus a 2-mode virtual knob
CrystalTopology make_cell() {
    CrystalTopology topo;
    topo.lattice_matrix = {{{7.92, 0, 0}, {0, 7.92, 0}, {0, 0, 7.92}}};
    std::vector<SpeciesDef> b = {
        {"Fe3+", 3, {{"r", 0.645}}}, {"Ti4+", 4, {{"r", 0.605}}},
        {"Mg2+", 2, {{"r", 0.720}}}, {"Zr4+", 4, {{"r", 0.720}}},
    };
    std::vector<std::size_t> b_idx;
    for (int ix = 0; ix < 2; ++ix)
        for (int iy = 0; iy < 2; ++iy)
            for (int iz = 0; iz < 2; ++iz) {
                WyckoffSite s;
                s.sublattice_id = 0;
                s.frac_coords = {0.25 + 0.5 * ix, 0.25 + 0.5 * iy, 0.25 + 0.5 * iz};
                b_idx.push_back(topo.sites.size());
                topo.sites.push_back(s);
            }
    for (std::size_t i = 0; i < 8; ++i)
        for (std::size_t j = 0; j < 8; ++j) {
            if (i == j) continue;
            int diff = 0;
            for (int d = 0; d < 3; ++d) diff += (topo.sites[i].frac_coords[d] != topo.sites[j].frac_coords[d]);
            if (diff == 1) topo.sites[i].neighbors.push_back({j, 3.96});
        }
    WyckoffSite v;
    v.sublattice_id = 1;
    v.frac_coords = {0, 0, 0};
    topo.sites.push_back(v);
    SublatticeDef sub_b{"B", b, b_idx};
    SublatticeDef sub_v{"Mode", {{"A", 0, {}}, {"B", 0, {}}}, {8}};
    sub_v.is_spatial = false;
    topo.sublattices = {sub_b, sub_v};
    return topo;
}

LocalPairLock no_zr_dimers() {
    return {"no_adj_Zr", 4.05, [](const SpeciesDef& a, const SpeciesDef& b, double) {
        return !(a.symbol == "Zr4+" && b.symbol == "Zr4+");
    }};
}

std::size_t count_zr(std::span<const std::size_t> c) {
    std::size_t n = 0;
    for (std::size_t i = 0; i < 8; ++i) n += (c[i] == 3);
    return n;
}

} // namespace

int main() {
    std::cout << "Engine guard tests\n";

    // 1. Asymmetric neighbour list: drop one direction of one bond
    {
        CrystalTopology topo = make_cell();
        drop_bond_at_site0(topo);
        InorganicSatCasEngine eng(topo);
        eng.add_charge_neutrality(24);
        eng.add_local_pair_lock(no_zr_dimers());
        eng.enable_space_group_symmetry_breaking();
        std::string msg;
        try { (void)eng.solve(10); } catch (const std::logic_error& e) { msg = e.what(); }
        report(msg.find("not invariant") != std::string::npos, "asymmetric pair-lock topology rejected", msg.substr(0, 90));
    }

    // 2. Same constraints without symmetry breaking: no invariance requirement, must solve
    {
        CrystalTopology topo = make_cell();
        drop_bond_at_site0(topo);
        InorganicSatCasEngine eng(topo);
        eng.add_charge_neutrality(24);
        eng.add_local_pair_lock(no_zr_dimers());
        bool threw = false;
        try { (void)eng.solve(10); } catch (const std::exception&) { threw = true; }
        report(!threw, "asymmetric topology allowed when symmetry breaking is off");
    }

    // 3. Non-invariant oracle (depends on what sits at site 0), caught by the audit
    {
        InorganicSatCasEngine eng(make_cell());
        eng.add_charge_neutrality(24);
        eng.enable_space_group_symmetry_breaking();
        eng.enable_oracle_symmetry_audit(8);
        eng.add_full_model_oracle([](std::span<const std::size_t> c, const CrystalTopology& t) {
            if (c[0] == 3) return std::vector<int>{-t.site_vars[0][3]};  // "Zr at site 0 is bad"
            return std::vector<int>{};
        });
        std::string msg;
        try { (void)eng.solve(100000); } catch (const std::logic_error& e) { msg = e.what(); }
        report(msg.find("not symmetry-invariant") != std::string::npos, "non-invariant oracle detected by audit", msg.substr(0, 90));
    }

    // 4. Oracle clause containing a literal that is TRUE in the rejected crystal
    {
        InorganicSatCasEngine eng(make_cell());
        eng.add_charge_neutrality(24);
        eng.add_full_model_oracle([](std::span<const std::size_t> c, const CrystalTopology& t) {
            return std::vector<int>{t.site_vars[0][c[0]]};  // positive literal: satisfied, not violated
        });
        std::string msg;
        try { (void)eng.solve(10); } catch (const std::invalid_argument& e) { msg = e.what(); }
        report(msg.find("true in the rejected crystal") != std::string::npos, "malformed oracle clause rejected", msg.substr(0, 90));
    }

    // 5. Invariant oracle (at most two Zr in the cell): audit passes, results identical to no audit
    {
        auto run = [](bool audit) {
            InorganicSatCasEngine eng(make_cell());
            eng.add_charge_neutrality(24);
            eng.add_local_pair_lock(no_zr_dimers());
            eng.enable_space_group_symmetry_breaking();
            if (audit) eng.enable_oracle_symmetry_audit(8);
            eng.add_full_model_oracle([](std::span<const std::size_t> c, const CrystalTopology& t) {
                std::vector<int> clause;
                if (count_zr(c) > 2) {
                    for (std::size_t i = 0; i < 8; ++i)
                        if (c[i] == 3) clause.push_back(-t.site_vars[i][3]);
                }
                return clause;
            });
            std::set<std::vector<std::size_t>> out;
            for (const auto& s : eng.solve(100000)) out.insert(s.species_per_site);
            return std::make_pair(out, eng.stats().oracle_symmetry_audits);
        };
        std::string err;
        try {
            const auto [plain, n0] = run(false);
            const auto [audited, n1] = run(true);
            report(plain == audited && n1 > 0 && n0 == 0, "invariant oracle passes audit with identical results",
                   std::to_string(plain.size()) + " solutions, " + std::to_string(n1) + " audit calls");
        } catch (const std::exception& e) {
            report(false, "invariant oracle passes audit with identical results", e.what());
        }
    }

    // 6. Invalid topologies are rejected at construction
    {
        auto expect_bad = [](const std::string& what, CrystalTopology topo) {
            std::string msg;
            try { InorganicSatCasEngine eng(std::move(topo)); } catch (const std::invalid_argument& e) { msg = e.what(); }
            report(!msg.empty(), "invalid topology rejected: " + what, msg.substr(0, 80));
        };
        { auto t = make_cell(); t.sites[3].neighbors.push_back({999, 3.96}); expect_bad("neighbour index out of range", t); }
        { auto t = make_cell(); t.sublattices[0].site_indices.push_back(2); expect_bad("site listed twice", t); }
        { auto t = make_cell(); t.sublattices[0].site_indices.pop_back(); expect_bad("site missing from sublattice", t); }
        { auto t = make_cell(); t.sites[0].sublattice_id = 7; expect_bad("sublattice_id out of range", t); }
        { auto t = make_cell(); t.sublattices[1].species.clear(); expect_bad("sublattice without species", t); }
        {
            auto t = make_cell();
            for (int k = 0; k < 61; ++k) t.sublattices[0].species.push_back({"X" + std::to_string(k), 3, {{"r", 0.6}}});
            expect_bad("65 species on one sublattice", t);
        }
        { auto t = make_cell(); t.sublattices[0].species[0].props["r"] = std::nan(""); expect_bad("NaN species property", t); }
    }

    // 7. Bad symprec is an error, not silently "no symmetry"
    {
        InorganicSatCasEngine eng(make_cell());
        bool threw = false;
        try { eng.enable_space_group_symmetry_breaking(-1.0); } catch (const std::invalid_argument&) { threw = true; }
        report(threw, "negative symprec rejected");
    }

    // 8. A pair lock added after solve() is re-checked for invariance on the next solve()
    {
        CrystalTopology topo = make_cell();
        drop_bond_at_site0(topo);
        InorganicSatCasEngine eng(topo);
        eng.add_charge_neutrality(24);
        eng.enable_space_group_symmetry_breaking();
        (void)eng.solve(3);  // no locks yet: fine
        eng.add_local_pair_lock(no_zr_dimers());
        std::string msg;
        try { (void)eng.solve(3); } catch (const std::logic_error& e) { msg = e.what(); }
        report(msg.find("not invariant") != std::string::npos, "lock added between solves is re-checked");
    }

    // 9. A bond from a site to its own periodic image bans "s next to s" at that site
    {
        CrystalTopology topo = make_cell();
        for (std::size_t i = 0; i < 8; ++i) topo.sites[i].neighbors.push_back({i, 3.96});
        InorganicSatCasEngine eng(topo);
        eng.add_charge_neutrality(24);
        eng.add_local_pair_lock(no_zr_dimers());
        bool any_zr = false;
        for (const auto& sol : eng.solve(100000))
            for (std::size_t i = 0; i < 8; ++i) any_zr |= (sol.species_per_site[i] == 3);
        report(!any_zr, "self-image bond forbids Zr entirely when Zr-Zr is locked");
    }

    // 10. A rule that is only asymmetric in argument order still forbids the pair both ways
    {
        auto count = [](bool asymmetric) {
            CrystalTopology topo = make_cell();
            keep_lower_neighbours_only(topo);  // Each bond visited in a single direction only
            InorganicSatCasEngine eng(topo);
            eng.add_charge_neutrality(24);
            eng.add_local_pair_lock({"ti_mg", 4.05, [asymmetric](const SpeciesDef& a, const SpeciesDef& b, double) {
                const bool hit = (a.symbol == "Ti4+" && b.symbol == "Mg2+");
                return asymmetric ? !hit : !(hit || (a.symbol == "Mg2+" && b.symbol == "Ti4+"));
            }});
            return eng.solve(1000000).size();
        };
        const std::size_t sym = count(false), asym = count(true);
        report(sym == asym, "one-directional rule is applied in both orders",
               std::to_string(asym) + " vs " + std::to_string(sym) + " solutions");
    }

    // 11. Solve budgets: a time limit stops a long enumeration early and says so
    {
        // 4x4x4 Fe/Ti/Mg cell without symmetry breaking: millions of solutions
        CrystalTopology topo;
        topo.lattice_matrix = {{{15.84, 0, 0}, {0, 15.84, 0}, {0, 0, 15.84}}};
        std::vector<std::size_t> idx;
        for (int i = 0; i < 64; ++i) {
            WyckoffSite s;
            s.sublattice_id = 0;
            s.frac_coords = {((i / 16) + 0.5) / 4, ((i / 4 % 4) + 0.5) / 4, ((i % 4) + 0.5) / 4};
            idx.push_back(topo.sites.size());
            topo.sites.push_back(s);
        }
        topo.sublattices = {SublatticeDef{"B", {{"Fe3+", 3, {}}, {"Ti4+", 4, {}}, {"Mg2+", 2, {}}}, idx}};
        auto run = [&](double seconds, std::size_t cap) {
            InorganicSatCasEngine eng(topo);
            eng.add_charge_neutrality(192);
            eng.set_time_limit(seconds);
            const auto t0 = std::chrono::steady_clock::now();
            const std::size_t n = eng.solve(cap).size();
            const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            return std::make_tuple(n, eng.last_solve_budget_exhausted(), dt);
        };
        const auto [n1, exhausted1, dt1] = run(0.3, 100000000);
        report(exhausted1 && n1 > 0 && dt1 < 3.0, "time limit stops enumeration and reports it",
               std::to_string(n1) + " solutions in " + std::to_string(dt1) + " s");
        const auto [n2, exhausted2, dt2] = run(0.0, 50);
        report(!exhausted2 && n2 == 50, "no budget: max_solutions reached, not reported as exhausted");
        (void)dt2;
    }

    // 12. A bond listed at only one of its two sites is still locked (audit #2 M-04)
    {
        auto count = [](bool one_sided) {
            CrystalTopology topo = make_cell();
            if (one_sided) keep_lower_neighbours_only(topo);  // Each bond listed at its higher-index site
            InorganicSatCasEngine eng(topo);
            eng.add_charge_neutrality(24);
            eng.add_local_pair_lock(no_zr_dimers());
            return eng.solve(1000000).size();
        };
        const std::size_t both = count(false), one = count(true);
        report(both == one, "one-sided neighbour edges are locked like two-sided ones",
               std::to_string(one) + " vs " + std::to_string(both) + " solutions");
    }

    // 13. Literals from user code: INT_MIN (abs() overflow) is rejected, not dereferenced
    {
        InorganicSatCasEngine eng(make_cell());
        eng.add_charge_neutrality(24);
        eng.add_full_model_oracle([](std::span<const std::size_t>, const CrystalTopology&) {
            return std::vector<int>{std::numeric_limits<int>::min()};
        });
        std::string msg;
        try { (void)eng.solve(5); } catch (const std::invalid_argument& e) { msg = e.what(); }
        report(msg.find("not a site variable") != std::string::npos, "oracle literal INT_MIN rejected cleanly");
    }

    // 14. Budget input validation; duplicate sublattice names
    {
        InorganicSatCasEngine eng(make_cell());
        bool nan_rejected = false;
        try { eng.set_time_limit(std::nan("")); } catch (const std::invalid_argument&) { nan_rejected = true; }
        eng.set_time_limit(std::numeric_limits<double>::infinity());  // = no limit
        eng.add_charge_neutrality(24);
        const std::size_t n = eng.solve(20).size();
        report(nan_rejected && n == 20 && !eng.last_solve_budget_exhausted(),
               "time limit: NaN rejected, +inf means unlimited");

        CrystalTopology topo = make_cell();
        topo.sublattices[1].name = "B";
        std::string msg;
        try { InorganicSatCasEngine dup(topo); } catch (const std::invalid_argument& e) { msg = e.what(); }
        report(msg.find("unique") != std::string::npos, "duplicate sublattice names rejected");
    }

    // 15. Partial-assignment checkers: exceptions propagate; the symmetry audit covers them
    {
        InorganicSatCasEngine eng(make_cell());
        eng.add_charge_neutrality(24);
        eng.add_partial_assignment_checker([](std::span<const SpeciesMask>, const CrystalTopology&) -> std::vector<int> {
            throw std::runtime_error("checker exploded");
        });
        std::string msg;
        try { (void)eng.solve(5); } catch (const std::runtime_error& e) { msg = e.what(); }
        report(msg == "checker exploded", "partial-checker exception propagates from solve()");

        InorganicSatCasEngine eng2(make_cell());
        eng2.add_charge_neutrality(24);
        eng2.enable_space_group_symmetry_breaking();
        eng2.enable_oracle_symmetry_audit(8);
        // Non-invariant: prunes whenever site 7 alone is decided as Zr (canonical crystals put
        // high species indices on late sites, so this branch is actually reached)
        eng2.add_partial_assignment_checker([](std::span<const SpeciesMask> d, const CrystalTopology& t) {
            return d[7] == (SpeciesMask{1} << 3) ? std::vector<int>{-t.site_vars[7][3]} : std::vector<int>{};
        });
        std::string msg2;
        try { (void)eng2.solve(100000); } catch (const std::logic_error& e) { msg2 = e.what(); }
        report(msg2.find("not symmetry-invariant") != std::string::npos, "audit flags a non-invariant partial checker");
    }

    // 16. Several solve() calls on one engine
    {
        InorganicSatCasEngine eng(make_cell());
        eng.enable_space_group_symmetry_breaking(1e-3);
        bool threw = false;
        try { eng.enable_space_group_symmetry_breaking(1e-5); } catch (const std::logic_error&) { threw = true; }
        report(threw, "enabling symmetry breaking twice throws logic_error");

        const auto configure = [](InorganicSatCasEngine& e) {
            e.add_charge_neutrality(24);
            e.add_local_pair_lock(no_zr_dimers());
            e.enable_space_group_symmetry_breaking(1e-3);
        };
        InorganicSatCasEngine single(make_cell());
        configure(single);
        std::set<std::vector<std::size_t>> all;
        for (const auto& s : single.solve(100000)) all.insert(s.species_per_site);

        InorganicSatCasEngine chunked(make_cell());
        configure(chunked);
        std::set<std::vector<std::size_t>> seen;
        std::size_t total = 0;
        for (;;) {
            const auto part = chunked.solve(7);
            if (part.empty()) break;
            for (const auto& s : part) seen.insert(s.species_per_site);
            total += part.size();
        }
        report(!all.empty() && seen == all && total == all.size(), "solve(7) in chunks enumerates exactly the single-shot set",
               std::to_string(all.size()) + " single-shot, " + std::to_string(total) + " chunked (" +
                   std::to_string(seen.size()) + " distinct)");

        // A gate added after a solve() must apply to the next one, root included: no B species
        // has r <= 0.1, so nothing may pass
        InorganicSatCasEngine later(make_cell());
        configure(later);
        const bool first = !later.solve(3).empty();
        later.add_symbolic_interval_gate("impossible", "mean_B_r - 0.1");
        report(first && later.solve(100000).empty(), "a gate added between solve() calls prunes the next call");
    }

    // 17. Re-entry: an oracle that touches its own engine mid-solve gets logic_error, which
    // solve() rethrows; the engine stays usable afterwards
    {
        InorganicSatCasEngine eng(make_cell());
        eng.add_charge_neutrality(24);
        bool reentered = false;
        eng.add_full_model_oracle([&](std::span<const std::size_t>, const CrystalTopology&) -> std::vector<int> {
            reentered = true;
            eng.add_symbolic_interval_gate("late", "mean_B_r - 5");
            return {};
        });
        std::string msg;
        try { (void)eng.solve(3); } catch (const std::logic_error& e) { msg = e.what(); }
        report(reentered && msg.find("busy") != std::string::npos, "adding a gate from inside an oracle throws logic_error",
               msg.substr(0, 80));

        InorganicSatCasEngine eng2(make_cell());
        eng2.add_charge_neutrality(24);
        eng2.add_full_model_oracle([&](std::span<const std::size_t>, const CrystalTopology&) -> std::vector<int> {
            (void)eng2.solve(1);
            return {};
        });
        std::string msg2;
        try { (void)eng2.solve(3); } catch (const std::logic_error& e) { msg2 = e.what(); }
        report(msg2.find("busy") != std::string::npos, "solve() from inside an oracle throws logic_error");
        bool usable = true;
        try { eng2.add_symbolic_interval_gate("after", "mean_B_r - 5"); } catch (...) { usable = false; }
        report(usable, "the engine accepts setup calls again after the failed solve()");
    }

    if (g_failures) {
        std::cout << g_failures << " FAILED\n";
        return 1;
    }
    std::cout << "ALL GUARD TESTS PASSED\n";
    return 0;
}
