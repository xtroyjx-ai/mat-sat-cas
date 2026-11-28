// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#pragma once
#include "cadical.hpp"
#include "mat_sat_cas/sym_interval_vm.hpp"
#include "mat_sat_cas/symmetry_breaker.hpp"
#include "mat_sat_cas/types.hpp"

#include <atomic>
#include <chrono>
#include <deque>
#include <exception>
#include <set>
#include <string>
#include <memory>
#include <unordered_map>
#include <unordered_set>

namespace mat_sat_cas {

struct EngineStats {
    std::size_t interval_conflicts = 0;
    std::size_t symmetry_conflicts = 0;
    std::size_t theory_propagations = 0;
    std::size_t lazy_reasons_materialized = 0;
    std::size_t guided_decisions = 0;
    std::size_t full_oracle_calls = 0;
    // Complete assignments that reached cb_check_found_model and were rejected there. With
    // effective propagation these stay near 0; growth means pruning got weaker.
    std::size_t leaf_gate_rejections = 0;
    std::size_t leaf_symmetry_rejections = 0;
    std::size_t symmetry_propagations = 0; // Lex-leader frontier literals queued
    std::size_t oracle_symmetry_audits = 0; // Extra oracle calls made by the symmetry audit
    std::size_t partial_checker_calls = 0;
    std::size_t partial_checker_conflicts = 0;  // Subtrees pruned by partial-assignment checkers
};

class InorganicSatCasEngine
    : public CaDiCaL::ExternalPropagator,
      public CaDiCaL::FixedAssignmentListener {
public:
    explicit InorganicSatCasEngine(CrystalTopology topo);
    ~InorganicSatCasEngine() override;

    // --- Composable Chemistry & Physics Setup API ---
    void add_charge_neutrality(int target_net_charge = 0);
    void add_local_pair_lock(const LocalPairLock& lock);
    void add_symbolic_interval_gate(const std::string& name, const std::string& expr_leq_zero);
    void add_full_model_oracle(FullCrystalVerifier verifier);
    // Prunes subtrees during search (called from propagation); see PartialAssignmentChecker
    void add_partial_assignment_checker(PartialAssignmentChecker checker);
    // Drops every oracle and partial checker (used by the Python binding's GC teardown)
    void clear_oracles() noexcept {
        if (busy_.load()) return;  // Never while solve() iterates over them
        full_oracles_.clear();
        partial_checkers_.clear();
    }
    // Symmetry breaking is only sound if every constraint is invariant under the space group.
    // Gates and charge neutrality are invariant by construction (sublattice-wide aggregates);
    // pair locks are checked on the first solve() (throws std::logic_error if the neighbour
    // lists are not symmetric). Oracles cannot be checked statically: they must give the same
    // verdict for symmetry-equivalent crystals, which enable_oracle_symmetry_audit() tests.
    void enable_space_group_symmetry_breaking(double symprec = 1e-3);

    // Debug aid: on every oracle call, also evaluate the oracle on up to `perms_per_call`
    // symmetry images of the candidate and throw std::logic_error from solve() if any verdict
    // differs. Costs that many extra oracle calls; no effect without symmetry breaking.
    void enable_oracle_symmetry_audit(std::size_t perms_per_call = 8);

    // Solve and return up to `max_solutions` symmetry-distinct verified crystals.
    // One call at a time: while solve() runs, solve() and every setup method throw
    // std::logic_error (re-entry from an oracle or checker, or a second thread)
    [[nodiscard]] std::vector<SolvedCrystal> solve(std::size_t max_solutions = 5);

    // Optional budgets for hard queries (<= 0 disables). The time limit is wall-clock per solve()
    // call; the conflict limit applies to each internal CaDiCaL search (one per returned crystal).
    // When a budget stops the search, solve() returns what it found so far and
    // last_solve_budget_exhausted() is true (so "no more crystals" and "gave up" are distinguishable).
    // NaN is rejected (std::invalid_argument); +inf or <= 0 disables; values are capped at 1e9 s
    void set_time_limit(double seconds);
    void set_conflict_limit(int conflicts);
    [[nodiscard]] bool last_solve_budget_exhausted() const noexcept { return budget_exhausted_; }

    [[nodiscard]] const EngineStats& stats() const noexcept { return stats_; }
    [[nodiscard]] const CrystalTopology& topology() const noexcept { return topo_; }
    [[nodiscard]] const SpaceGroupSymmetryBreaker* symmetry_info() const noexcept {
        return sym_breaker_.get();
    }

    // --- CaDiCaL FixedAssignmentListener ---
    void notify_fixed_assignment(int lit) override;

    // --- CaDiCaL IPASIR-UP ExternalPropagator ---
    void notify_assignment(const std::vector<int>& lits) override;
    void notify_new_decision_level() override;
    void notify_backtrack(size_t new_level) override;

    int  cb_decide() override;
    int  cb_propagate() override;
    int  cb_add_reason_clause_lit(int propagated_lit) override;

    bool cb_has_external_clause(bool& is_forgettable) override;
    int  cb_add_external_clause_lit() override;
    bool cb_check_found_model(const std::vector<int>& model) override;

private:
    enum class SourceKind : uint8_t { INTERVAL_GATE, SYMMETRY_PERM };

    struct LazyReasonRecord {
        SourceKind kind;
        std::size_t source_idx;     // Gate index or permutation index
        std::size_t trail_snap_len; // Prefix of `trail_` active strictly before `propagated_lit`
    };

    struct TrailEntry {
        std::size_t level;
        int lit;
        std::size_t site_idx;
        SpeciesMask prev_mask;
    };

    CaDiCaL::Solver solver_;
    CrystalTopology topo_;
    std::vector<SymIntervalGate> gates_;
    std::vector<SublatticeHullCache> gate_caches_; // One reusable cache per gate (hot path)
    std::vector<FullCrystalVerifier> full_oracles_;
    std::vector<PartialAssignmentChecker> partial_checkers_;
    std::unique_ptr<SpaceGroupSymmetryBreaker> sym_breaker_;
    LexScanState lex_state_;

    // Reversible state
    std::size_t level_ = 0;
    std::vector<SpeciesMask> root_domains_;
    std::vector<SpeciesMask> domains_;
    std::vector<TrailEntry> trail_;
    std::vector<int> fixed_root_lits_;
    std::unordered_set<int> fixed_root_set_;
    bool dirty_since_last_prop_ = true;

    // Theory propagation & lazy reason state
    std::deque<int> prop_queue_;
    std::unordered_set<int> queued_set_;
    std::unordered_map<int, LazyReasonRecord> lazy_reasons_;
    int current_reason_lit_ = 0;
    std::vector<int> active_reason_clause_;
    std::size_t reason_cursor_ = 0;

    // External conflict clauses
    std::deque<std::vector<int>> ext_clauses_;
    std::size_t ext_cursor_ = 0;

    EngineStats stats_{};

    // Invariance guards
    std::set<std::pair<int, int>> lock_clauses_; // Pair-lock binary clauses as sorted var pairs
    bool invariance_checked_ = false;
    std::size_t oracle_audit_perms_ = 0;
    std::size_t oracle_audit_cursor_ = 0;
    std::string pending_error_;      // Set inside a CaDiCaL callback, thrown from solve()
    bool pending_error_is_logic_ = true;
    std::exception_ptr pending_exception_; // Exception thrown by an oracle, rethrown from solve()

    // Budgets
    struct DeadlineTerminator final : CaDiCaL::Terminator {
        std::chrono::steady_clock::time_point deadline{};
        bool terminate() override { return std::chrono::steady_clock::now() >= deadline; }
    };
    DeadlineTerminator deadline_;
    double time_limit_s_ = 0.0;
    int conflict_limit_ = 0;
    bool budget_exhausted_ = false;

    // Set for the duration of solve() and of every setup method (see BusyScope in engine.cpp)
    std::atomic<bool> busy_{false};

    void check_constraint_invariance();
    void fail_from_callback(std::string message, bool is_logic_error);

    void encode_one_hot_sites();
    static void apply_lit_to_mask(
        int lit, const CrystalTopology& topo, std::vector<SpeciesMask>& doms) noexcept;
    [[nodiscard]] bool lit_is_satisfied(int lit) const noexcept;
    [[nodiscard]] bool lit_is_falsified(int lit) const noexcept;

    [[nodiscard]] std::vector<int> extract_minimal_core(
        SourceKind kind,
        std::size_t source_idx,
        std::size_t trail_limit,
        std::optional<int> assumed_false_lit) const;
};

} // namespace mat_sat_cas