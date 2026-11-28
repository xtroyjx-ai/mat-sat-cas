// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

// Unit tests for the interval VM's constant handling.
//
// Every gate result must ENCLOSE the exact real value of the expression, where species
// properties are taken as the exact doubles given and literals as the exact decimals written.
// Today's failure mode this guards against: SymEngine folding "0.1 + 0.2 - 0.3" in double
// arithmetic to 5.55e-17, so a residual that is exactly 0 (satisfied) reads as a violation.

#include "mat_sat_cas/sym_interval_vm.hpp"

#include <symengine/add.h>
#include <symengine/mul.h>
#include <symengine/number.h>
#include <symengine/parser.h>
#include <symengine/pow.h>
#include <symengine/rational.h>
#include <symengine/subs.h>
#include <symengine/symbol.h>

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace mat_sat_cas;

namespace {

int g_failures = 0;

// One configurable site with a single species, so observables are exact doubles
CrystalTopology make_topo(double r) {
    CrystalTopology topo;
    WyckoffSite site;
    site.sublattice_id = 0;
    site.frac_coords = {0.0, 0.0, 0.0};
    topo.sites.push_back(site);
    topo.sublattices.push_back(SublatticeDef{"B", {{"Zr4+", 4, {{"r", r}}}}, {0}});
    topo.finalize_variables();
    return topo;
}

// Checks lower <= exact <= upper and that the enclosure is tight (width <= max_width)
void expect_encloses(const std::string& expr, double r, long double exact, long double max_width) {
    const CrystalTopology topo = make_topo(r);
    const SymIntervalGate gate("t", expr, topo);
    const SpeciesMask dom[1] = {1};
    const Ival v = gate.eval_direct(dom);
    const bool ok = (static_cast<long double>(v.lower()) <= exact) &&
                    (exact <= static_cast<long double>(v.upper())) &&
                    (static_cast<long double>(v.upper()) - v.lower() <= max_width);
    std::cout << (ok ? "  ok   " : "  FAIL ") << expr << "  ->  [" << v.lower() << ", " << v.upper()
              << "]  exact " << static_cast<double>(exact) << "\n";
    if (!ok) ++g_failures;
}

// n_sites on one sublattice; site i gets species choice[i] (species "S<k>" with prop m = m_vals[k])
struct MultiSite {
    CrystalTopology topo;
    std::vector<SpeciesMask> dom;
};
MultiSite make_multi(const std::vector<std::size_t>& choice, const std::vector<double>& m_vals) {
    MultiSite ms;
    std::vector<SpeciesDef> species;
    for (std::size_t k = 0; k < m_vals.size(); ++k) species.push_back({"S" + std::to_string(k), 0, {{"m", m_vals[k]}}});
    std::vector<std::size_t> idx;
    for (std::size_t i = 0; i < choice.size(); ++i) {
        WyckoffSite site;
        site.sublattice_id = 0;
        site.frac_coords = {double(i) / choice.size(), 0.0, 0.0};
        ms.topo.sites.push_back(site);
        idx.push_back(i);
        ms.dom.push_back(SpeciesMask{1} << choice[i]);
    }
    ms.topo.sublattices.push_back(SublatticeDef{"B", species, idx});
    ms.topo.finalize_variables();
    return ms;
}

// Exact-boundary check on an n-site sublattice with `hits` sites of species S1: the exact
// residual is 0, so the enclosure must contain 0 (a non-power-of-two n makes 1/n inexact)
void expect_zero_enclosed(const std::string& expr, std::size_t n, std::size_t hits) {
    std::vector<std::size_t> choice(n, 0);
    for (std::size_t i = 0; i < hits; ++i) choice[i] = 1;
    const MultiSite ms = make_multi(choice, {0.0, 1.0});
    const SymIntervalGate gate("z", expr, ms.topo);
    const Ival v = gate.eval_direct(ms.dom);
    const bool ok = v.lower() <= 0.0 && 0.0 <= v.upper();
    std::cout << (ok ? "  ok   " : "  FAIL ") << expr << " (N=" << n << ")  ->  [" << v.lower() << ", "
              << v.upper() << "]\n";
    if (!ok) ++g_failures;
}

// Outside the real domain (e.g. sqrt of a negative): the gate must make no claim
void expect_no_claim(const std::string& expr, double m) {
    const MultiSite ms = make_multi({0}, {m});
    const SymIntervalGate gate("d", expr, ms.topo);
    const Ival v = gate.eval_direct(ms.dom);
    const bool ok = v.lower() == -std::numeric_limits<double>::infinity();
    std::cout << (ok ? "  ok   " : "  FAIL ") << expr << " at m=" << m << " makes no claim  ->  ["
              << v.lower() << ", " << v.upper() << "]\n";
    if (!ok) ++g_failures;
}

// Both fractions of S0 and S1 are exactly 0 (every site is S2), so log(frac0) - log(frac1) is
// (-inf) - (-inf) = NaN: undefined, so the gate must make no claim (not be laundered into a bound)
void expect_no_claim_at_zero_fracs(const std::string& expr) {
    const MultiSite ms = make_multi({2, 2, 2}, {0.0, 0.0, 0.0});
    const SymIntervalGate gate("n", expr, ms.topo);
    const Ival v = gate.eval_direct(ms.dom);
    const bool ok = !(v.lower() > 0.0);
    std::cout << (ok ? "  ok   " : "  FAIL ") << expr << " with both fractions 0 is not pruned  ->  ["
              << v.lower() << ", " << v.upper() << "]\n";
    if (!ok) ++g_failures;
}

// Must be rejected at compile time with std::invalid_argument
void expect_rejected(const std::string& label, const std::string& expr, std::size_t n_species = 2,
                     double prop = 0.5) {
    std::vector<double> m_vals(n_species, prop);
    const MultiSite ms = make_multi({0}, m_vals);
    std::string what;
    try {
        const SymIntervalGate gate("r", expr, ms.topo);
    } catch (const std::invalid_argument& e) {
        what = e.what();
    }
    const bool ok = !what.empty();
    std::cout << (ok ? "  ok   " : "  FAIL ") << label << " rejected" << (ok ? ": " + what.substr(0, 70) : "") << "\n";
    if (!ok) ++g_failures;
}

// Exact value of a double as a SymEngine rational
SymEngine::RCP<const SymEngine::Basic> exact_of(double d) {
    int e = 0;
    const double m = std::frexp(d, &e);
    return SymEngine::mul(SymEngine::integer(static_cast<long long>(std::ldexp(m, 53))),
                          SymEngine::pow(SymEngine::integer(2), SymEngine::integer(e - 53)));
}
int exact_sign(const SymEngine::RCP<const SymEngine::Basic>& x) {
    const auto& n = SymEngine::down_cast<const SymEngine::Number&>(*x);
    return n.is_zero() ? 0 : (n.is_negative() ? -1 : 1);
}

// Random +,-,*,/ and integer-power gates over mean/sum/frac observables on sublattices of random
// size 1..12, checked against SymEngine's exact rational value. Any rounding-direction error in
// the arithmetic (policy, CSE across mode switches, scale_factor) shows up as a miss.
void expect_exact_arithmetic_enclosure(int n_exprs) {
    std::mt19937_64 rng(777);
    std::uniform_int_distribution<int> small(1, 9);
    long misses = 0, checked = 0;
    std::function<std::string(int)> gen = [&](int depth) -> std::string {
        const int pick = std::uniform_int_distribution<int>(0, depth <= 0 ? 3 : 9)(rng);
        switch (pick) {
            case 0: return "mean_B_m";
            case 1: return "frac_B_S1";
            case 2: return "sum_B_m";
            case 3: return "(" + std::to_string(small(rng)) + "/" + std::to_string(small(rng) + 2) + ")";
            case 4: case 5: return "(" + gen(depth - 1) + " + " + gen(depth - 1) + ")";
            case 6: return "(" + gen(depth - 1) + " - " + gen(depth - 1) + ")";
            case 7: return "(" + gen(depth - 1) + " * " + gen(depth - 1) + ")";
            case 8: return "(" + gen(depth - 1) + " / " + gen(depth - 1) + ")";
            default: return "(" + gen(depth - 1) + ")^" + std::to_string(std::uniform_int_distribution<int>(-2, 3)(rng));
        }
    };
    for (int t = 0; t < n_exprs; ++t) {
        const std::size_t n = std::uniform_int_distribution<std::size_t>(1, 12)(rng);
        const double m0 = std::uniform_real_distribution<double>(-2, 2)(rng);
        const double m1 = std::uniform_real_distribution<double>(-2, 2)(rng);
        std::vector<std::size_t> choice(n);
        std::size_t hits = 0;
        for (auto& c : choice) { c = rng() & 1; hits += c; }
        const MultiSite ms = make_multi(choice, {m0, m1});
        const std::string expr = gen(3);
        Ival v;
        try {
            const SymIntervalGate gate("x", expr, ms.topo);
            v = gate.eval_direct(ms.dom);
        } catch (const std::invalid_argument&) {
            continue; // e.g. a constant subexpression SymEngine folds to 1/0
        }
        // Exact reference
        auto sum_m = SymEngine::add(SymEngine::mul(SymEngine::integer(static_cast<long>(n - hits)), exact_of(m0)),
                                    SymEngine::mul(SymEngine::integer(static_cast<long>(hits)), exact_of(m1)));
        SymEngine::map_basic_basic sub;
        sub[SymEngine::symbol("sum_B_m")] = sum_m;
        sub[SymEngine::symbol("mean_B_m")] = SymEngine::div(sum_m, SymEngine::integer(static_cast<long>(n)));
        sub[SymEngine::symbol("frac_B_S1")] = SymEngine::div(SymEngine::integer(static_cast<long>(hits)),
                                                              SymEngine::integer(static_cast<long>(n)));
        SymEngine::RCP<const SymEngine::Basic> exact;
        try {
            exact = SymEngine::parse(expr)->subs(sub);
        } catch (const std::exception&) {
            continue;
        }
        if (!SymEngine::is_a<SymEngine::Rational>(*exact) && !SymEngine::is_a<SymEngine::Integer>(*exact)) continue; // 1/0 etc.
        if (!std::isfinite(v.lower()) && !std::isfinite(v.upper())) continue; // Whole line: no claim
        ++checked;
        const bool lo_ok = !std::isfinite(v.lower()) || exact_sign(SymEngine::sub(exact, exact_of(v.lower()))) >= 0;
        const bool hi_ok = !std::isfinite(v.upper()) || exact_sign(SymEngine::sub(exact_of(v.upper()), exact)) >= 0;
        if (!(lo_ok && hi_ok)) {
            if (misses < 5) std::cout << "         miss: " << expr << " (N=" << n << ") -> [" << v.lower() << ", " << v.upper() << "]\n";
            ++misses;
        }
    }
    const bool ok = misses == 0 && checked > n_exprs / 2;
    std::cout << (ok ? "  ok   " : "  FAIL ") << "random arithmetic vs exact rationals: " << checked
              << " checked, " << misses << " missed the exact value\n";
    if (!ok) ++g_failures;
}

// Randomized enclosure check for transcendental opcodes against long double references.
// Without outward ulp-widening, glibc's exp/sin/cos bounds miss the true value for ~1.5-5% of
// arguments, so this fails loudly if the widening is removed.
void expect_transc_enclosure(const std::string& name, const std::string& expr,
                             std::function<double(std::mt19937_64&)> draw,
                             std::function<long double(long double)> ref,
                             long double budget_ulps, bool absolute) {
    std::mt19937_64 rng(12345);
    constexpr int kTopos = 500, kSpecies = 60;
    long misses = 0, too_wide = 0, samples = 0;
    for (int t = 0; t < kTopos; ++t) {
        CrystalTopology topo;
        WyckoffSite site;
        site.sublattice_id = 0;
        site.frac_coords = {0.0, 0.0, 0.0};
        topo.sites.push_back(site);
        std::vector<SpeciesDef> species;
        for (int k = 0; k < kSpecies; ++k) species.push_back({"S" + std::to_string(k), 0, {{"x", draw(rng)}}});
        topo.sublattices.push_back(SublatticeDef{"B", species, {0}});
        topo.finalize_variables();
        const SymIntervalGate gate(name, expr, topo);
        for (int k = 0; k < kSpecies; ++k) {
            const SpeciesMask dom[1] = {SpeciesMask{1} << k};
            const Ival v = gate.eval_direct(dom);
            const long double exact = ref(static_cast<long double>(topo.sublattices[0].species[k].props.at("x")));
            ++samples;
            if (!(static_cast<long double>(v.lower()) <= exact && exact <= static_cast<long double>(v.upper()))) ++misses;
            // Width budget in ulps, relative to the result or (sin/cos) absolute: Boost's interval
            // range reduction by an enclosure of pi already costs up to ~94 absolute ulps
            const long double scale = absolute ? 1.0L : std::max(std::fabs(exact), 1e-300L);
            if ((static_cast<long double>(v.upper()) - v.lower()) / scale > budget_ulps * 2.220446049250313e-16L) ++too_wide;
        }
    }
    const bool ok = (misses == 0 && too_wide == 0);
    std::cout << (ok ? "  ok   " : "  FAIL ") << name << ": " << samples << " samples, " << misses
              << " missed the true value, " << too_wide << " wider than " << static_cast<double>(budget_ulps)
              << (absolute ? " absolute" : "") << " ulps\n";
    if (!ok) ++g_failures;
}

} // namespace

int main() {
    std::cout.precision(17);
    std::cout << "Interval VM constant enclosure tests\n";

    // Exact decimal folding: real value is exactly 0
    expect_encloses("0.1 + 0.2 - 0.3", 0.0, 0.0L, 1e-15L);
    expect_encloses("1.38 + 1.40 - 2.78", 0.0, 0.0L, 1e-15L);
    // Exponent / leading-dot forms
    expect_encloses(".5 + 2.5E+2 - 250.5", 0.0, 0.0L, 1e-12L);
    expect_encloses("1e-3*1000 - 1", 0.0, 0.0L, 1e-15L);
    // A double property against a decimal literal: the double 0.3 is 0.29999999999999998889...,
    // so the exact residual is about -1.11e-17 and must be inside the interval
    expect_encloses("mean_B_r - 0.3", 0.3, static_cast<long double>(0.3) - 0.3L, 1e-15L);
    // Digits inside identifiers are not literals
    expect_encloses("frac_B_Zr4_p - 1", 0.7, 0.0L, 1e-15L);
    // Non-dyadic rational exponent: 8^(1/3) == 2 exactly
    expect_encloses("8^(1/3) - 2", 0.0, 0.0L, 1e-12L);
    expect_encloses("mean_B_r^(1/3) - 2", 8.0, 0.0L, 1e-12L);
    // Coefficient within 1e-20 of -1 must not be mistaken for exact -1 (unary NEG). The constant
    // term keeps SymEngine from merging this into (1 - c)*r, which would hide the coefficient
    expect_encloses("-(100000000000000000001/100000000000000000000)*mean_B_r + 0.5", 0.5,
                    -0.5e-20L, 1e-15L);
    // Exponent within 1e-15 of 1/2 must not be compiled as an exact sqrt
    expect_encloses("mean_B_r^(500000000000001/1000000000000000) - mean_B_r^(1/2)", 4.0,
                    std::pow(4.0L, 0.500000000000001L) - 2.0L, 1e-12L);

    std::cout << "Rounding canary\n";
    {
        const Ival third = Ival(1.0) / Ival(3.0);
        // Exact check without long double: 3*lower < 1 < 3*upper, computed exactly via fma
        const bool lower_ok = std::fma(3.0, third.lower(), -1.0) < 0.0;
        const bool upper_ok = std::fma(3.0, third.upper(), -1.0) > 0.0;
        const bool ok = lower_ok && upper_ok;
        std::cout << (ok ? "  ok   " : "  FAIL ") << "Ival(1)/Ival(3) is a proper enclosure (directed rounding active)  ["
                  << third.lower() << ", " << third.upper() << "]\n";
        if (!ok) ++g_failures;
    }

    std::cout << "Exact boundaries on non-power-of-two sublattices\n";
    expect_zero_enclosed("1/81 - frac_B_S1^4", 3, 1);
    expect_zero_enclosed("frac_B_S1^4 - 1/81", 3, 1);
    expect_zero_enclosed("4/9 - frac_B_S1^2", 3, 2);
    expect_zero_enclosed("1/625 - frac_B_S1^4", 5, 1);
    expect_zero_enclosed("27/343 - frac_B_S1^3", 7, 3);
    expect_zero_enclosed("1/49 - mean_B_m", 49, 1);
    expect_zero_enclosed("mean_B_m - 1/49", 49, 1);

    std::cout << "Exponents 0 and 1 (literals are opaque, so SymEngine does not simplify them)\n";
    expect_encloses("mean_B_r^0 - 0.5", -0.25, 0.5L, 0.0L);
    expect_encloses("mean_B_r^0 - 1", 0.0, 0.0L, 0.0L);
    expect_encloses("mean_B_r^(2-2) - 0.5", 2.5, 0.5L, 0.0L);
    expect_encloses("mean_B_r^1 + 0.5", -0.25, 0.25L, 0.0L);
    expect_encloses("mean_B_r^(3-2) + 0.5", -0.25, 0.25L, 0.0L);
    expect_encloses("mean_B_r^(1.0) + 0.5", -0.25, 0.25L, 0.0L);
    expect_no_claim("sqrt(mean_B_m)^0 - 0.5", -2.0);

    std::cout << "Domain errors make no claim\n";
    expect_no_claim("1 - sqrt(mean_B_m)", -2.0);
    expect_no_claim("sqrt(mean_B_m) - 1", -2.0);
    expect_no_claim("1 - mean_B_m^(1/2)", -2.0);
    expect_no_claim("1 - mean_B_m^(3/2)", -2.0);
    expect_no_claim("1 - mean_B_m^(1/3)", -2.0);
    expect_no_claim("1 - log(mean_B_m)", -2.0);

    expect_no_claim_at_zero_fracs("1 + exp(log(frac_B_S0) - log(frac_B_S1))");
    expect_no_claim_at_zero_fracs("2 + sin(log(frac_B_S0) - log(frac_B_S1))");
    expect_no_claim_at_zero_fracs("2 + cos(log(frac_B_S0) - log(frac_B_S1))");
    expect_no_claim_at_zero_fracs("1 + (log(frac_B_S0) - log(frac_B_S1))^(1/2)");

    std::cout << "Sublattice names that are prefixes of each other\n";
    {
        CrystalTopology topo;
        for (int i = 0; i < 2; ++i) {
            WyckoffSite site;
            site.sublattice_id = static_cast<std::size_t>(i);
            site.frac_coords = {0.5 * i, 0.0, 0.0};
            topo.sites.push_back(site);
        }
        topo.sublattices.push_back(SublatticeDef{"B", {{"X", 0, {{"q", 1.0}}}}, {0}});
        topo.sublattices.push_back(SublatticeDef{"B_oct", {{"Y", 0, {{"r", 2.0}}}}, {1}});
        topo.finalize_variables();
        std::string what = "ok";
        Ival v;
        try {
            const SymIntervalGate gate("p", "mean_B_oct_r - 2", topo);
            const SpeciesMask dom[2] = {1, 1};
            v = gate.eval_direct(dom);
        } catch (const std::exception& e) {
            what = e.what();
        }
        const bool ok = what == "ok" && v.lower() <= 0.0 && 0.0 <= v.upper();
        std::cout << (ok ? "  ok   " : "  FAIL ") << "mean_B_oct_r binds to sublattice B_oct, not B ("
                  << what.substr(0, 60) << ")\n";
        if (!ok) ++g_failures;
    }

    std::cout << "Malformed / adversarial gates rejected\n";
    expect_rejected("integer exponent beyond int range", "mean_B_m^4294967298");
    expect_rejected("constant beyond double range", "mean_B_m - 1" + std::string(400, '0'));
    expect_rejected("decimal exponent 1e999999999", "mean_B_m - 1e999999999");
    expect_rejected("decimal scale 1e-999999999", "mean_B_m - 1e-999999999");
    expect_rejected("NaN species property", "mean_B_m - 1", 2, std::numeric_limits<double>::quiet_NaN());
    // SymEngine folds integer powers while parsing: these used to hang before any limit applied
    expect_rejected("literal power 2^999999999", "mean_B_m - 2^999999999");
    // __c<k> names the internal literal symbols; "__c0 - 5" used to evaluate to 5 - 5
    expect_rejected("reserved identifier __c0", "__c0 - 5");
    expect_rejected("reserved identifier __x", "mean_B_m + __x");
    {
        // 2^(2^30) as nested squares: SymEngine never folds it (literals are opaque), and the
        // compiler's bounded folding stops early, so this must finish promptly, either rejected
        // as out of double range or as a sound (overflowed) enclosure
        std::string tower = "2";
        for (int k = 0; k < 30; ++k) tower = "(" + tower + ")^2";
        const MultiSite ms = make_multi({0}, {0.5, 0.5});
        const auto t0 = std::chrono::steady_clock::now();
        std::string outcome;
        try {
            const SymIntervalGate gate("t", "mean_B_m - " + tower, ms.topo);
            const Ival v = gate.eval_direct(ms.dom);
            outcome = v.lower() == -std::numeric_limits<double>::infinity() ? "sound enclosure" : "WRONG enclosure";
        } catch (const std::invalid_argument&) {
            outcome = "rejected";
        }
        const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const bool ok = dt < 1.0 && outcome != "WRONG enclosure";
        std::cout << (ok ? "  ok   " : "  FAIL ") << "tower of 30 nested squares: " << outcome << " in " << dt << " s\n";
        if (!ok) ++g_failures;
    }
    expect_rejected("8,000 nested parentheses", "mean_B_m - " + std::string(8000, '(') + "1" + std::string(8000, ')'));
    {
        std::string deep = "mean_B_m";
        for (int k = 0; k < 100; ++k) deep = "mean_B_m + exp(" + deep + ")";
        expect_rejected("expression nested 100 deep (VM stack 64)", deep);
    }
    {
        std::string many;
        for (int k = 0; k < 40; ++k) many += (k ? " + frac_B_S" : "frac_B_S") + std::to_string(k);
        expect_rejected("gate with 40 observables (limit 32)", many + " - 1", 40);
    }

    std::cout << "Exact rational arithmetic\n";
    expect_exact_arithmetic_enclosure(2000);

    std::cout << "Transcendental enclosure tests (vs long double)\n";
    using D = std::uniform_real_distribution<double>;
    const auto log_uniform = [](double lo, double hi) {
        return [lo, hi](std::mt19937_64& g) { return std::exp(D(std::log(lo), std::log(hi))(g)); };
    };
    expect_transc_enclosure("exp", "exp(mean_B_x)", [](std::mt19937_64& g) { return D(-30, 30)(g); },
                            [](long double x) { return expl(x); }, 32, false);
    expect_transc_enclosure("log", "log(mean_B_x)", log_uniform(1e-6, 1e6),
                            [](long double x) { return logl(x); }, 32, false);
    expect_transc_enclosure("sin", "sin(mean_B_x)", [](std::mt19937_64& g) { return D(-50, 50)(g); },
                            [](long double x) { return sinl(x); }, 128, true);
    expect_transc_enclosure("cos", "cos(mean_B_x)", [](std::mt19937_64& g) { return D(-50, 50)(g); },
                            [](long double x) { return cosl(x); }, 128, true);
    // Large arguments: soundness only (range reduction widens these by design)
    expect_transc_enclosure("sin large", "sin(mean_B_x)", [](std::mt19937_64& g) { return D(-1e6, 1e6)(g); },
                            [](long double x) { return sinl(x); }, 1e9, true);
    expect_transc_enclosure("cos large", "cos(mean_B_x)", [](std::mt19937_64& g) { return D(-1e6, 1e6)(g); },
                            [](long double x) { return cosl(x); }, 1e9, true);
    expect_transc_enclosure("pow 1/3", "mean_B_x^(1/3)", log_uniform(1e-3, 1e3),
                            [](long double x) { return powl(x, 1.0L / 3.0L); }, 32, false);
    expect_transc_enclosure("pow 0.7", "mean_B_x^0.7", log_uniform(1e-3, 1e3),
                            // 7/10 is not a double: the exponent enclosure alone is ~17 ulps wide here
                            [](long double x) { return powl(x, 0.7L); }, 64, false);

    if (g_failures) {
        std::cout << g_failures << " FAILED\n";
        return 1;
    }
    std::cout << "ALL INTERVAL VM TESTS PASSED\n";
    return 0;
}
