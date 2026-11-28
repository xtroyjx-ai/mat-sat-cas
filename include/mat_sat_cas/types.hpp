// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#pragma once
#include <array>
#include <bit>
#include <algorithm>
#include <boost/numeric/interval.hpp>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <functional>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

namespace mat_sat_cas {

// ---------------------------------------------------------------------------------------------
// Interval rounding: the FPU stays in round-UPWARD for the whole computation and never switches.
//
// Boost's default policies switch the rounding mode around every bound (round down, compute,
// round up, compute). GCC does not reliably respect those switches even with -frounding-math
// (GCC bug 34678): it may compute x/y once and reuse it for both bounds. Observed here:
// Ival(1)/Ival(3) came out as the point [0.33333333333333337, 0.33333333333333337], whose lower
// bound is above 1/3. With a single fixed mode there is nothing to reorder across:
//   * + - * / : Boost's "opp" scheme, lower bounds as -((-x) op y) under round-upward
//   * sqrt    : lower bound = predecessor of the upward-rounded result (correctly rounded sqrt
//               results in the two directions differ by at most one ulp)
//   * exp/log/sin/cos/...: one libm call, widened kTranscUlps ulps each way. libm neither honours
//               the rounding mode nor rounds correctly (measured on glibc 2.41: 1.5-5% of
//               directed-rounding bounds miss by up to 0.5 ulp), so the only assumption left is
//               that its error stays below kTranscUlps ulps
// ---------------------------------------------------------------------------------------------
inline constexpr int kTranscUlps = 4;

[[nodiscard]] inline double ulps_down(double x) noexcept {
    for (int k = 0; k < kTranscUlps; ++k) x = std::nextafter(x, -std::numeric_limits<double>::infinity());
    return x;
}
[[nodiscard]] inline double ulps_up(double x) noexcept {
    for (int k = 0; k < kTranscUlps; ++k) x = std::nextafter(x, std::numeric_limits<double>::infinity());
    return x;
}

struct UpwardOnlyRounding : boost::numeric::interval_lib::rounded_arith_opp<double> {
    double sqrt_down(const double& x) {
        const double s = std::sqrt(x); // Round-upward: s >= sqrt(x)
        return std::max(0.0, std::nextafter(s, -std::numeric_limits<double>::infinity()));
    }
    double sqrt_up(const double& x) { return std::sqrt(x); }
    double median(const double& x, const double& y) { return (x + y) / 2; } // Heuristics only
#define MSC_TRANSC(f)                                                         \
    double f##_down(const double& x) { return ulps_down(std::f(x)); }        \
    double f##_up(const double& x) { return ulps_up(std::f(x)); }
    MSC_TRANSC(exp) MSC_TRANSC(log) MSC_TRANSC(sin) MSC_TRANSC(cos) MSC_TRANSC(tan)
    MSC_TRANSC(asin) MSC_TRANSC(acos) MSC_TRANSC(atan) MSC_TRANSC(sinh) MSC_TRANSC(cosh)
    MSC_TRANSC(tanh) MSC_TRANSC(asinh) MSC_TRANSC(acosh) MSC_TRANSC(atanh)
#undef MSC_TRANSC
};

// Public interval type: every operation sets round-upward itself and restores the caller's mode,
// so it is safe in any code.
using IvalPolicy = boost::numeric::interval_lib::policies<
    boost::numeric::interval_lib::save_state<UpwardOnlyRounding>,
    boost::numeric::interval_lib::checking_base<double>>;
using Ival = boost::numeric::interval<double, IvalPolicy>;

// Engine-internal fast type: no per-operation mode handling. ONLY valid inside a
// RoundUpwardScope; outside one, its bounds are silently wrong.
using IvalFast = boost::numeric::interval<double, boost::numeric::interval_lib::policies<
    boost::numeric::interval_lib::save_state_nothing<UpwardOnlyRounding>,
    boost::numeric::interval_lib::checking_base<double>>>;

// RAII: saves the caller's rounding mode, sets round-upward, restores on scope exit
using RoundUpwardScope = boost::numeric::interval_lib::save_state<UpwardOnlyRounding>;

[[nodiscard]] inline bool rounding_is_upward() noexcept { return std::fegetround() == FE_UPWARD; }

[[nodiscard]] inline Ival to_public(const IvalFast& v) noexcept { return Ival(v.lower(), v.upper()); }

using SpeciesMask = uint64_t;

[[nodiscard]] inline constexpr SpeciesMask full_mask(std::size_t n_species) noexcept {
    return (n_species >= 64) ? ~uint64_t{0} : ((uint64_t{1} << n_species) - 1ULL);
}
[[nodiscard]] inline constexpr bool is_singleton(SpeciesMask m) noexcept {
    return std::has_single_bit(m);
}
[[nodiscard]] inline constexpr std::size_t min_species(SpeciesMask m) noexcept {
    return static_cast<std::size_t>(std::countr_zero(m));
}
[[nodiscard]] inline constexpr std::size_t max_species(SpeciesMask m) noexcept {
    return static_cast<std::size_t>(63 - std::countl_zero(m));
}

// Converts "Zr4+" -> "Zr4_p", "O2-" -> "O2_m" for clean SymEngine symbol parsing
[[nodiscard]] inline std::string sanitize_chem_token(std::string_view raw) {
    std::string out;
    out.reserve(raw.size() + 2);
    for (char c : raw) {
        if (c == '+')      out += "_p";
        else if (c == '-') out += "_m";
        else if (c == '.') out += "_";
        else               out.push_back(c);
    }
    return out;
}

struct SpeciesDef {
    std::string symbol;         // e.g., "Fe3+", "Vacancy"
    int formal_charge = 0;      // e.g., +3, 0, -2
    std::unordered_map<std::string, double> props; // {"r": 0.645, "dmi": 1.0, ...}
};

struct NeighborEdge {
    std::size_t target_site;
    double distance_A;
};

struct WyckoffSite {
    std::size_t sublattice_id;
    std::array<double, 3> frac_coords;
    std::vector<NeighborEdge> neighbors;
};

struct SublatticeDef {
    std::string name; // e.g., "A", "B", "O", "Geom"
    std::vector<SpeciesDef> species;
    std::vector<std::size_t> site_indices; // Indices into CrystalTopology::sites
    // false for global design knobs (terrace angle, strain mode): hidden from spglib and
    // held fixed by every symmetry permutation, so supercell translations survive
    bool is_spatial = true;
};

struct CrystalTopology {
    // Row-major 3x3 lattice vectors (a, b, c in Angstroms)
    std::array<std::array<double, 3>, 3> lattice_matrix{{{1,0,0}, {0,1,0}, {0,0,1}}};
    std::vector<SublatticeDef> sublattices;
    std::vector<WyckoffSite> sites;

    // Auto-indexed map: x_vars[site][species_idx] -> DIMACS variable (>= 1)
    std::vector<std::vector<int>> site_vars;
    // Reverse lookup: var_to_site_species[dimacs_var] -> {site_idx, species_idx}
    std::vector<std::pair<std::size_t, std::size_t>> var_lookup;
    int max_var = 0;

    void finalize_variables() {
        site_vars.resize(sites.size());
        var_lookup.assign(1, {0, 0}); // 1-indexed DIMACS padding
        max_var = 0;
        for (std::size_t i = 0; i < sites.size(); ++i) {
            const auto& sub = sublattices[sites[i].sublattice_id];
            site_vars[i].resize(sub.species.size());
            for (std::size_t s = 0; s < sub.species.size(); ++s) {
                const int v = ++max_var;
                site_vars[i][s] = v;
                var_lookup.emplace_back(i, s);
            }
        }
    }
};

struct LocalPairLock {
    std::string name;
    double max_distance_A = 4.0;
    std::function<bool(const SpeciesDef&, const SpeciesDef&, double)> allowed;
};

struct SolvedCrystal {
    std::vector<std::size_t> species_per_site;
    std::vector<std::string> symbols_per_site;
    std::unordered_map<std::string, double> gate_values;
};

using FullCrystalVerifier = std::function<std::vector<int>(
    std::span<const std::size_t> species_per_site,
    const CrystalTopology& topo)>;

// Checks a PARTIAL assignment (current per-site species domains). Returns empty if it cannot rule
// the subtree out, otherwise a conflict clause every literal of which is false under the current
// assignment, and which no valid completion satisfies the negation of (i.e. a sound lemma).
using PartialAssignmentChecker = std::function<std::vector<int>(
    std::span<const SpeciesMask> domains,
    const CrystalTopology& topo)>;

} // namespace mat_sat_cas