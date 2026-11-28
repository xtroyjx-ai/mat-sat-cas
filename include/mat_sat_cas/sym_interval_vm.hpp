// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#pragma once
#include "mat_sat_cas/types.hpp"
#include <string>
#include <vector>

namespace mat_sat_cas {

enum class ObsKind : uint8_t {
    SUBLATTICE_MEAN_PROP, // mean_<sublattice>_<prop>
    SUBLATTICE_SUM_PROP,  // sum_<sublattice>_<prop>
    SPECIES_FRAC,         // frac_<sublattice>_<sanitized_species>
    SPECIES_COUNT         // count_<sublattice>_<sanitized_species>
};

struct ObservableBinding {
    std::string symbol_name;
    ObsKind kind;
    std::size_t sublattice_id;
    std::size_t target_species_idx = 0; // Used for SPECIES_FRAC / SPECIES_COUNT
    // Pre-extracted per-species scalar contribution on this sublattice
    std::vector<double> species_contrib;
    // Outward-rounded enclosure of 1 / N_sub for MEAN and FRAC (1 for SUM and COUNT). A rounded
    // double would not contain 1/3, 1/5, ... and could prune crystals exactly on a gate boundary
    IvalFast scale_factor{1.0, 1.0};
};

enum class OpCode : uint8_t {
    PUSH_CONST, PUSH_OBS,
    ADD, SUB, MUL, DIV, NEG,
    SQUARE, POW_INT,
    POW_REAL, // x^r for constant non-integer r; r enclosed in constants_[index], base must be >= 0
    SQRT, EXP, LOG, SIN, COS, ABS
};

struct BytecodeInst {
    OpCode op;
    std::size_t index = 0; // Constant table index or observable index
    int int_param = 0;     // Exponent for POW_INT
};

// Precomputed O(M) prefix/suffix interval sums enabling O(1) exact outward-rounded site overrides
struct SublatticeHullCache {
    // Indexed by [obs_idx]
    std::vector<IvalFast> base_obs_values;
    // Indexed by [obs_idx][local_pos_in_sublattice]: sum of all OTHER sites in sublattice != local_pos
    std::vector<std::vector<IvalFast>> sum_excluding_pos;
    // Scratch reused across rebuilds (build_cache_into keeps capacity, so no per-call allocation)
    std::vector<IvalFast> site_hulls, prefix, suffix;
};

// Compile-time limits (std::invalid_argument when exceeded): they bound the fixed-size
// evaluation buffers and the compiler's recursion, so hostile or huge gates fail cleanly
inline constexpr std::size_t kMaxGateExprBytes = 16384;
inline constexpr std::size_t kMaxAstDepth = 128;
inline constexpr std::size_t kMaxVmStack = 64;
inline constexpr std::size_t kMaxGateObservables = 32;

class SymIntervalGate {
public:
    // Compiles `expr_leq_zero`: violation triggers whenever evaluated interval has .lower() > 0.0
    SymIntervalGate(std::string name, const std::string& expr_leq_zero, const CrystalTopology& topo);

    [[nodiscard]] const std::string& name() const noexcept { return name_; }
    [[nodiscard]] const std::vector<ObservableBinding>& observables() const noexcept { return obs_; }

    // Builds prefix/suffix interval cache over current domain masks in O(N_sites)
    [[nodiscard]] SublatticeHullCache build_cache(std::span<const SpeciesMask> domains) const;
    // Same, refilling `cache` in place (hot path: reuses its buffers)
    void build_cache_into(std::span<const SpeciesMask> domains, SublatticeHullCache& cache) const;

    // Evaluates residual interval over cached base observables
    [[nodiscard]] Ival eval_cached(const SublatticeHullCache& cache) const noexcept;

    // O(1) probe: evaluates residual interval if `site_idx` had mask narrowed to `override_mask`
    [[nodiscard]] Ival eval_with_site_override(
        const SublatticeHullCache& cache,
        std::size_t site_idx,
        SpeciesMask override_mask) const noexcept;

    // Direct evaluation (used during backward greedy core minimization)
    [[nodiscard]] Ival eval_direct(std::span<const SpeciesMask> domains) const noexcept;

    // Computes total Jacobian-weighted uncertainty contributed by unassigned `site_idx`
    [[nodiscard]] double site_uncertainty_score(
        const SublatticeHullCache& cache,
        std::size_t site_idx,
        SpeciesMask mask) const noexcept;

private:
    std::string name_;
    const CrystalTopology& topo_;
    std::vector<ObservableBinding> obs_;
    // Verified enclosures of the exact constants (decimal literals are parsed as rationals)
    std::vector<IvalFast> constants_;
    std::vector<BytecodeInst> program_;
    // Compiled symbolic partial derivatives d(gate)/d(obs_m) for each observable m
    std::vector<std::vector<BytecodeInst>> jacobian_programs_;

    // Maps global site index -> position inside its sublattice (built once)
    std::vector<std::size_t> site_to_local_pos_;

    // Requires an active RoundUpwardScope (aborts otherwise)
    [[nodiscard]] IvalFast run_vm(
        const std::vector<BytecodeInst>& prog,
        std::span<const IvalFast> obs_vals) const noexcept;

    [[nodiscard]] static IvalFast hull_for_mask(
        SpeciesMask mask,
        std::span<const double> species_contrib) noexcept;
};

} // namespace mat_sat_cas