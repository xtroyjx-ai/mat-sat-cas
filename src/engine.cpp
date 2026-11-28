// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#include "mat_sat_cas/engine.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

namespace mat_sat_cas {

namespace {

// Claims the engine for one public call. solve() runs user callbacks (and, from Python, without
// the GIL), so without this an oracle could add constraints or call solve() mid-search, or a
// second thread could drive the same CaDiCaL instance
struct BusyScope {
    std::atomic<bool>& flag;
    BusyScope(std::atomic<bool>& f, const char* what) : flag(f) {
        if (flag.exchange(true)) {
            throw std::logic_error(std::string(what) + " called while the engine is busy (from inside an oracle "
                                   "or checker during solve(), or from a second thread); an engine runs one "
                                   "call at a time.");
        }
    }
    ~BusyScope() { flag.store(false); }
    BusyScope(const BusyScope&) = delete;
    BusyScope& operator=(const BusyScope&) = delete;
};

// A literal from user code (oracles, checkers) names a site variable: nonzero, not INT_MIN (whose
// negation and abs() overflow), and within the variable range
[[nodiscard]] bool is_site_literal(int lit, int max_var) noexcept {
    return lit != 0 && lit != std::numeric_limits<int>::min() && std::abs(lit) <= max_var;
}

// Trust boundary: topologies arrive from Python with every field writable. Reject anything that
// would index out of bounds or overflow the 64-bit species masks before it reaches the engine.
void validate_topology(const CrystalTopology& topo) {
    if (topo.sites.empty() || topo.sublattices.empty()) {
        throw std::invalid_argument("CrystalTopology needs at least one site and one sublattice.");
    }
    for (const auto& row : topo.lattice_matrix)
        for (double v : row)
            if (!std::isfinite(v)) throw std::invalid_argument("Non-finite lattice_matrix entry.");
    std::vector<std::size_t> seen(topo.sites.size(), 0);
    std::set<std::string> names;
    for (const auto& sub : topo.sublattices) {
        if (sub.name.empty() || !names.insert(sub.name).second) {
            throw std::invalid_argument("Sublattice names must be non-empty and unique ('" + sub.name + "').");
        }
    }
    for (std::size_t sid = 0; sid < topo.sublattices.size(); ++sid) {
        const auto& sub = topo.sublattices[sid];
        if (sub.species.empty() || sub.species.size() > 64) {
            throw std::invalid_argument("Sublattice '" + sub.name + "' must have 1..64 species (has " +
                                        std::to_string(sub.species.size()) + ").");
        }
        for (const auto& sp : sub.species) {
            if (std::abs(sp.formal_charge) > 1000) {
                throw std::invalid_argument("Species '" + sp.symbol + "' has implausible formal charge " +
                                            std::to_string(sp.formal_charge) + ".");
            }
            for (const auto& [key, val] : sp.props) {
                if (!std::isfinite(val)) {
                    throw std::invalid_argument("Species '" + sp.symbol + "' has non-finite property '" + key + "'.");
                }
            }
        }
        for (std::size_t idx : sub.site_indices) {
            if (idx >= topo.sites.size() || topo.sites[idx].sublattice_id != sid) {
                throw std::invalid_argument("Sublattice '" + sub.name + "' lists site " + std::to_string(idx) +
                                            ", which does not exist or belongs to another sublattice.");
            }
            if (++seen[idx] > 1) {
                throw std::invalid_argument("Site " + std::to_string(idx) + " listed twice in sublattice '" +
                                            sub.name + "'.");
            }
        }
    }
    for (std::size_t i = 0; i < topo.sites.size(); ++i) {
        const auto& site = topo.sites[i];
        if (site.sublattice_id >= topo.sublattices.size()) {
            throw std::invalid_argument("Site " + std::to_string(i) + " has out-of-range sublattice_id.");
        }
        if (seen[i] != 1) {
            throw std::invalid_argument("Site " + std::to_string(i) + " is missing from its sublattice's site_indices.");
        }
        for (double c : site.frac_coords)
            if (!std::isfinite(c)) throw std::invalid_argument("Non-finite frac_coords on site " + std::to_string(i) + ".");
        for (const auto& e : site.neighbors) {
            if (e.target_site >= topo.sites.size() || !std::isfinite(e.distance_A) || e.distance_A < 0.0) {
                throw std::invalid_argument("Invalid neighbour edge on site " + std::to_string(i) + ".");
            }
        }
    }
}

} // namespace

InorganicSatCasEngine::InorganicSatCasEngine(CrystalTopology topo)
    : topo_(std::move(topo)) {

    validate_topology(topo_);

    // Chronological backtracking can leave lower-level literals above higher-level ones on the
    // trail; the engine's trail_/domains_ bookkeeping assumes level order. Must be set before
    // any clause is added.
    solver_.set("chrono", 0);

    is_lazy = false;                 // Enable eager mid-trail notifications & BCP hooks
    are_reasons_forgettable = false; // Mathematical interval/symmetry lemmas hold universally

    topo_.finalize_variables();

    root_domains_.resize(topo_.sites.size());
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        const std::size_t n_sp = topo_.sublattices[topo_.sites[i].sublattice_id].species.size();
        root_domains_[i] = full_mask(n_sp);
    }
    domains_ = root_domains_;

    solver_.connect_external_propagator(this);
    solver_.connect_fixed_listener(this);

    for (int v = 1; v <= topo_.max_var; ++v) {
        solver_.add_observed_var(v);
    }
    encode_one_hot_sites();
}

InorganicSatCasEngine::~InorganicSatCasEngine() {
    solver_.disconnect_fixed_listener();
    solver_.disconnect_external_propagator();
}

void InorganicSatCasEngine::encode_one_hot_sites() {
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        const auto& vars = topo_.site_vars[i];
        for (int v : vars) solver_.add(v);
        solver_.add(0);
        for (std::size_t a = 0; a < vars.size(); ++a) {
            for (std::size_t b = a + 1; b < vars.size(); ++b) {
                solver_.add(-vars[a]);
                solver_.add(-vars[b]);
                solver_.add(0);
            }
        }
    }
}

void InorganicSatCasEngine::add_charge_neutrality(int target_net_charge) {
    const BusyScope busy(busy_, "add_charge_neutrality");
    // Dynamic Programming BDD / Multi-valued Adder over formal site charges (exact CNF)
    // dp[charge_sum] -> auxiliary DIMACS var representing prefix sum == charge_sum
    // The DP has one auxiliary per reachable prefix sum: bound its size before building it
    {
        // Per site: one auxiliary per (reachable prefix sum, species) plus one per new sum, and at
        // most span + 1 reachable sums, so this bounds the auxiliary-variable count
        long long span = 0, max_species = 0;
        for (const auto& site : topo_.sites) {
            const auto& sp = topo_.sublattices[site.sublattice_id].species;
            int lo = sp[0].formal_charge, hi = lo;
            for (const auto& s : sp) { lo = std::min(lo, s.formal_charge); hi = std::max(hi, s.formal_charge); }
            span += hi - lo;
            max_species = std::max<long long>(max_species, static_cast<long long>(sp.size()));
        }
        const long long aux_bound = static_cast<long long>(topo_.sites.size()) * (span + 1) * (max_species + 1);
        if (aux_bound > 20'000'000LL || solver_.vars() + aux_bound >= std::numeric_limits<int>::max()) {
            throw std::invalid_argument("Charge-neutrality encoding too large (up to " + std::to_string(aux_bound) +
                                        " auxiliary variables; charge span " + std::to_string(span) + " over " +
                                        std::to_string(topo_.sites.size()) + " sites).");
        }
    }
    int aux_var = solver_.vars();
    std::map<int, int> dp;
    const int zero_var = ++aux_var;
    solver_.add(zero_var); solver_.add(0); // Base case: sum == 0 is True
    dp[0] = zero_var;

    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        const auto& sub = topo_.sublattices[topo_.sites[i].sublattice_id];
        std::map<int, std::vector<std::pair<int, int>>> transitions;

        for (const auto& [prev_sum, prev_v] : dp) {
            for (std::size_t s = 0; s < sub.species.size(); ++s) {
                const int next_sum = prev_sum + sub.species[s].formal_charge;
                transitions[next_sum].emplace_back(prev_v, topo_.site_vars[i][s]);
            }
        }

        std::map<int, int> next_dp;
        for (const auto& [sum_val, incoming] : transitions) {
            const int sum_v = ++aux_var;
            next_dp[sum_val] = sum_v;

            // Forward implication: (prev_v /\ x(i, s)) -> sum_v
            std::vector<int> support_vars;
            support_vars.reserve(incoming.size());
            for (const auto& [pv, xv] : incoming) {
                solver_.add(-pv); solver_.add(-xv); solver_.add(sum_v); solver_.add(0);
                // Auxiliary wire w -> (pv /\ xv) for backward completeness (only this direction
                // is needed: w is free to be false when pv /\ xv holds)
                const int w = ++aux_var;
                solver_.add(-w); solver_.add(pv); solver_.add(0);
                solver_.add(-w); solver_.add(xv); solver_.add(0);
                support_vars.push_back(w);
            }
            // Backward implication: sum_v -> OR_k(w_k)
            solver_.add(-sum_v);
            for (int w : support_vars) solver_.add(w);
            solver_.add(0);
        }
        dp = std::move(next_dp);
    }

    auto it = dp.find(target_net_charge);
    if (it == dp.end()) {
        // Unsatisfiable stoichiometry: add empty clause
        solver_.add(0);
    } else {
        solver_.add(it->second);
        solver_.add(0);
    }
}

void InorganicSatCasEngine::add_local_pair_lock(const LocalPairLock& lock) {
    const BusyScope busy(busy_, "add_local_pair_lock");
    // Compiles local chemical "lock-and-key" incompatibilities directly into binary CNF clauses.
    // A pair is forbidden if the rule rejects it in either order, so results never depend on
    // site numbering. A bond from a site to its own periodic image (period-1 supercell axis)
    // makes "species s next to s" a ban on s at that site.
    // Edges are read in both directions (deduplicated through lock_clauses_), so a bond listed at
    // only one of its two sites is still locked
    invariance_checked_ = false;
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        const auto& sub_i = topo_.sublattices[topo_.sites[i].sublattice_id];
        for (const auto& edge : topo_.sites[i].neighbors) {
            const std::size_t j = edge.target_site;
            if (edge.distance_A > lock.max_distance_A) continue;
            if (j == i) {
                for (std::size_t s = 0; s < sub_i.species.size(); ++s) {
                    if (!lock.allowed(sub_i.species[s], sub_i.species[s], edge.distance_A)) {
                        const int a = topo_.site_vars[i][s];
                        if (!lock_clauses_.insert({a, a}).second) continue;
                        solver_.add(-a);
                        solver_.add(0);
                    }
                }
                continue;
            }

            const auto& sub_j = topo_.sublattices[topo_.sites[j].sublattice_id];
            for (std::size_t si = 0; si < sub_i.species.size(); ++si) {
                for (std::size_t sj = 0; sj < sub_j.species.size(); ++sj) {
                    if (!lock.allowed(sub_i.species[si], sub_j.species[sj], edge.distance_A) ||
                        !lock.allowed(sub_j.species[sj], sub_i.species[si], edge.distance_A)) {
                        const int a = topo_.site_vars[i][si];
                        const int b = topo_.site_vars[j][sj];
                        if (!lock_clauses_.insert({std::min(a, b), std::max(a, b)}).second) continue;
                        solver_.add(-a);
                        solver_.add(-b);
                        solver_.add(0);
                    }
                }
            }
        }
    }
}

void InorganicSatCasEngine::add_symbolic_interval_gate(
    const std::string& name, const std::string& expr_leq_zero) {
    const BusyScope busy(busy_, "add_symbolic_interval_gate");
    gates_.emplace_back(name, expr_leq_zero, topo_);
    gate_caches_.resize(gates_.size());
    dirty_since_last_prop_ = true;  // A gate added between solve() calls must see the root
}

void InorganicSatCasEngine::add_full_model_oracle(FullCrystalVerifier verifier) {
    const BusyScope busy(busy_, "add_full_model_oracle");
    full_oracles_.push_back(std::move(verifier));
}

void InorganicSatCasEngine::set_conflict_limit(int conflicts) {
    const BusyScope busy(busy_, "set_conflict_limit");
    conflict_limit_ = conflicts;
}

void InorganicSatCasEngine::set_time_limit(double seconds) {
    const BusyScope busy(busy_, "set_time_limit");
    if (std::isnan(seconds)) throw std::invalid_argument("time limit must not be NaN");
    time_limit_s_ = (!std::isfinite(seconds) || seconds <= 0.0) ? 0.0 : std::min(seconds, 1e9);
}

void InorganicSatCasEngine::add_partial_assignment_checker(PartialAssignmentChecker checker) {
    const BusyScope busy(busy_, "add_partial_assignment_checker");
    partial_checkers_.push_back(std::move(checker));
    dirty_since_last_prop_ = true;
}

void InorganicSatCasEngine::enable_space_group_symmetry_breaking(double symprec) {
    const BusyScope busy(busy_, "enable_space_group_symmetry_breaking");
    // Lex-leader clauses and lazy reasons of a previous breaker stay in the solver and refer to
    // its permutation indices, so the group cannot be swapped out
    if (sym_breaker_) throw std::logic_error("Space-group symmetry breaking is already enabled on this engine.");
    sym_breaker_ = std::make_unique<SpaceGroupSymmetryBreaker>(topo_, symprec);
    sym_breaker_->init_scan_state(lex_state_);
    invariance_checked_ = false;
}

void InorganicSatCasEngine::enable_oracle_symmetry_audit(std::size_t perms_per_call) {
    const BusyScope busy(busy_, "enable_oracle_symmetry_audit");
    oracle_audit_perms_ = perms_per_call;
}

void InorganicSatCasEngine::check_constraint_invariance() {
    invariance_checked_ = true;
    if (!sym_breaker_) return;
    const auto& perms = sym_breaker_->permutations();
    for (std::size_t p = 0; p < perms.size(); ++p) {
        const auto& perm = perms[p];
        const auto image = [&](int var) {
            const auto [site, sp] = topo_.var_lookup[var];
            return topo_.site_vars[perm[site]][sp];
        };
        for (const auto& [a, b] : lock_clauses_) {
            const int ia = image(a), ib = image(b);
            if (!lock_clauses_.contains({std::min(ia, ib), std::max(ia, ib)})) {
                const auto [sa, spa] = topo_.var_lookup[a];
                const auto [sb, spb] = topo_.var_lookup[b];
                throw std::logic_error(
                    "Pair-lock constraints are not invariant under space-group permutation " +
                    std::to_string(p) + ": the forbidden pair on sites " + std::to_string(sa) + "-" +
                    std::to_string(sb) + " has no counterpart on sites " + std::to_string(perm[sa]) +
                    "-" + std::to_string(perm[sb]) + ". The neighbour lists are probably asymmetric "
                    "(an edge missing in one direction or at one site). Symmetry breaking would "
                    "prune valid crystals; fix the topology or disable symmetry breaking.");
            }
        }
    }
}

void InorganicSatCasEngine::fail_from_callback(std::string message, bool is_logic_error) {
    if (pending_error_.empty()) {
        pending_error_ = std::move(message);
        pending_error_is_logic_ = is_logic_error;
    }
    solver_.terminate();
}

void InorganicSatCasEngine::apply_lit_to_mask(
    int lit, const CrystalTopology& topo, std::vector<SpeciesMask>& doms) noexcept {
    if (!is_site_literal(lit, topo.max_var)) return;
    const int var = std::abs(lit);
    const auto [site, sp] = topo.var_lookup[var];
    if (lit > 0) {
        // Intersect with singleton bit so contradicting an already-cleared bit yields 0
        doms[site] &= (uint64_t{1} << sp);
    } else {
        doms[site] &= ~(uint64_t{1} << sp);
    }
}

bool InorganicSatCasEngine::lit_is_satisfied(int lit) const noexcept {
    const int var = std::abs(lit);
    const auto [site, sp] = topo_.var_lookup[var];
    const SpeciesMask bit = (uint64_t{1} << sp);
    return (lit > 0) ? (domains_[site] == bit) : ((domains_[site] & bit) == 0);
}

bool InorganicSatCasEngine::lit_is_falsified(int lit) const noexcept {
    return lit_is_satisfied(-lit);
}

void InorganicSatCasEngine::notify_fixed_assignment(int lit) {
    // The listener reports every fixed variable, including the charge-neutrality DP auxiliaries;
    // only site variables carry meaning for the theory
    if (!is_site_literal(lit, topo_.max_var)) return;
    const int var = std::abs(lit);
    apply_lit_to_mask(lit, topo_, root_domains_);
    apply_lit_to_mask(lit, topo_, domains_);
    if (fixed_root_set_.insert(lit).second) fixed_root_lits_.push_back(lit);
    if (sym_breaker_) SpaceGroupSymmetryBreaker::mark_site_changed(lex_state_, topo_.var_lookup[var].first);
    dirty_since_last_prop_ = true;
}

void InorganicSatCasEngine::notify_assignment(const std::vector<int>& lits) {
    for (int lit : lits) {
        if (!is_site_literal(lit, topo_.max_var)) continue;
        const int var = std::abs(lit);
        const auto [site, _] = topo_.var_lookup[var];
        trail_.push_back(TrailEntry{level_, lit, site, domains_[site]});
        apply_lit_to_mask(lit, topo_, domains_);
        if (sym_breaker_) SpaceGroupSymmetryBreaker::mark_site_changed(lex_state_, site);
    }
    dirty_since_last_prop_ = true;
}

void InorganicSatCasEngine::notify_new_decision_level() {
    ++level_;
}

void InorganicSatCasEngine::notify_backtrack(size_t new_level) {
    level_ = new_level;
    if (sym_breaker_) SpaceGroupSymmetryBreaker::backtrack_scan_state(lex_state_, new_level);
    while (!trail_.empty() && trail_.back().level > level_) {
        // Keep root restrictions CaDiCaL fixed after this entry was recorded
        const std::size_t s = trail_.back().site_idx;
        domains_[s] = trail_.back().prev_mask & root_domains_[s];
        trail_.pop_back();
    }
    if (level_ == 0) {
        // Rebuild from the fixed root, then re-apply level-0 trail entries that CaDiCaL assigned
        // but has not (yet) reported as fixed
        domains_ = root_domains_;
        for (const auto& entry : trail_) apply_lit_to_mask(entry.lit, topo_, domains_);
    }
    prop_queue_.clear();
    queued_set_.clear();
    dirty_since_last_prop_ = true;
}

int InorganicSatCasEngine::cb_propagate() {
    if (pending_exception_ || !pending_error_.empty()) return 0;  // Aborting: do no more work
    // 1. Drain already-discovered forced theory literals first
    while (!prop_queue_.empty()) {
        const int next_lit = prop_queue_.front();
        prop_queue_.pop_front();
        queued_set_.erase(next_lit);

        if (lit_is_satisfied(next_lit)) continue;
        if (lit_is_falsified(next_lit)) {
            // Forced literal collided with a concurrent BCP assignment -> emit external conflict
            const auto& rec = lazy_reasons_.at(next_lit);
            auto core = extract_minimal_core(rec.kind, rec.source_idx, rec.trail_snap_len, next_lit);
            core.insert(core.begin(), next_lit);
            ext_clauses_.push_back(std::move(core));
            return 0;
        }
        ++stats_.theory_propagations;
        return next_lit;
    }

    if (!dirty_since_last_prop_ || !ext_clauses_.empty()) return 0;
    dirty_since_last_prop_ = false;

    const std::size_t snap_len = trail_.size();

    // 2. 3D Space-Group Symmetry Scan (Conflict + Frontier Unit Propagation)
    if (sym_breaker_ && sym_breaker_->num_symmetries() > 0) {
        std::vector<SymmetryForcedLit> sym_props;
        auto conflict_perm = sym_breaker_->scan_incremental(domains_, lex_state_, level_, sym_props);
        if (conflict_perm.has_value()) {
            ++stats_.symmetry_conflicts;
            ext_clauses_.push_back(
                extract_minimal_core(SourceKind::SYMMETRY_PERM, *conflict_perm, snap_len, std::nullopt));
            return 0;
        }
        for (const auto& sp : sym_props) {
            if (!lit_is_satisfied(sp.propagated_lit) && !queued_set_.contains(sp.propagated_lit)) {
                ++stats_.symmetry_propagations;
                lazy_reasons_[sp.propagated_lit] = {SourceKind::SYMMETRY_PERM, sp.perm_idx, snap_len};
                prop_queue_.push_back(sp.propagated_lit);
                queued_set_.insert(sp.propagated_lit);
            }
        }
    }

    // 2b. Partial-assignment checkers (e.g. optimistic-completion physics bounds)
    for (std::size_t c = 0; c < partial_checkers_.size(); ++c) {
        ++stats_.partial_checker_calls;
        std::vector<int> clause;
        try {
            clause = partial_checkers_[c](domains_, topo_);
        } catch (...) {
            if (!pending_exception_) pending_exception_ = std::current_exception();
            solver_.terminate();
            return 0;
        }
        if (clause.empty()) continue;
        // Audit: the symmetry images of a pruned partial assignment must be pruned too
        if (oracle_audit_perms_ > 0 && sym_breaker_ && sym_breaker_->num_symmetries() > 0) {
            const auto& perms = sym_breaker_->permutations();
            const std::size_t n = std::min(oracle_audit_perms_, perms.size());
            std::vector<SpeciesMask> img(domains_.size());
            for (std::size_t k = 0; k < n; ++k) {
                const auto& perm = perms[oracle_audit_cursor_++ % perms.size()];
                for (std::size_t i = 0; i < domains_.size(); ++i) img[i] = domains_[perm[i]];
                ++stats_.oracle_symmetry_audits;
                bool img_pruned = false;
                try {
                    img_pruned = !partial_checkers_[c](img, topo_).empty();
                } catch (...) {
                    if (!pending_exception_) pending_exception_ = std::current_exception();
                    solver_.terminate();
                    return 0;
                }
                if (!img_pruned) {
                    fail_from_callback("Partial-assignment checker " + std::to_string(c) + " is not "
                                       "symmetry-invariant: it prunes a partial assignment but not a "
                                       "symmetry-equivalent image of it.", true);
                    return 0;
                }
            }
        }
        for (int lit : clause) {
            if (!is_site_literal(lit, topo_.max_var) || !lit_is_falsified(lit)) {
                fail_from_callback("Partial-assignment checker " + std::to_string(c) + " returned literal " +
                                   std::to_string(lit) + ", which is not false under the current assignment.", false);
                return 0;
            }
        }
        ++stats_.partial_checker_conflicts;
        ext_clauses_.push_back(std::move(clause));
        prop_queue_.clear();
        queued_set_.clear();
        return 0;
    }

    // 3. Continuous Interval Gates: Violation Check + O(1) Forward Bounds Filtering
    for (std::size_t g = 0; g < gates_.size(); ++g) {
        SublatticeHullCache& cache = gate_caches_[g];
        gates_[g].build_cache_into(domains_, cache);
        const Ival base_res = gates_[g].eval_cached(cache);

        // 3a. Entire subtree infeasible (.lower() > 0.0) -> extract MUS conflict clause
        if (base_res.lower() > 0.0) {
            ++stats_.interval_conflicts;
            ext_clauses_.push_back(
                extract_minimal_core(SourceKind::INTERVAL_GATE, g, snap_len, std::nullopt));
            prop_queue_.clear();
            queued_set_.clear();
            return 0;
        }

        // 3b. Entire subtree guaranteed safe for this gate (.upper() <= 0.0) -> zero work needed!
        if (base_res.upper() <= 0.0) continue;

        // 3c. Borderline hull (lower <= 0 < upper): probe unassigned sites in O(1) to prune dead species
        for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
            const SpeciesMask dm = domains_[i];
            if (is_singleton(dm) || dm == 0) continue;

            SpeciesMask iter = dm;
            while (iter != 0) {
                const std::size_t s = min_species(iter);
                iter &= (iter - 1ULL);

                const Ival probe = gates_[g].eval_with_site_override(cache, i, (uint64_t{1} << s));
                if (probe.lower() > 0.0) {
                    const int forced_neg_lit = -topo_.site_vars[i][s];
                    if (!queued_set_.contains(forced_neg_lit)) {
                        lazy_reasons_[forced_neg_lit] = {SourceKind::INTERVAL_GATE, g, snap_len};
                        prop_queue_.push_back(forced_neg_lit);
                        queued_set_.insert(forced_neg_lit);
                    }
                }
            }
        }
    }

    // Pop first queued propagation if any were found
    while (!prop_queue_.empty()) {
        const int next_lit = prop_queue_.front();
        prop_queue_.pop_front();
        queued_set_.erase(next_lit);
        if (!lit_is_satisfied(next_lit)) {
            ++stats_.theory_propagations;
            return next_lit;
        }
    }
    return 0;
}

int InorganicSatCasEngine::cb_add_reason_clause_lit(int propagated_lit) {
    if (current_reason_lit_ != propagated_lit) {
        // Materialize minimal reason clause lazily ON DEMAND!
        ++stats_.lazy_reasons_materialized;
        const auto& rec = lazy_reasons_.at(propagated_lit);
        active_reason_clause_ = extract_minimal_core(
            rec.kind, rec.source_idx, rec.trail_snap_len, propagated_lit);
        active_reason_clause_.insert(active_reason_clause_.begin(), propagated_lit);
        current_reason_lit_ = propagated_lit;
        reason_cursor_ = 0;
        // The core is read from the trail prefix recorded at propagation time, which is only right
        // while that prefix is still assigned (true with chrono=0 and current CaDiCaL). Check it
        // rather than hand CaDiCaL a clause that does not imply the literal
        for (std::size_t k = 1; k < active_reason_clause_.size(); ++k) {
            if (!lit_is_falsified(active_reason_clause_[k])) {
                fail_from_callback("Internal error: lazy reason for literal " + std::to_string(propagated_lit) +
                                   " contains literal " + std::to_string(active_reason_clause_[k]) +
                                   ", which is not false; please report this. Discard this engine.", true);
                break;
            }
        }
    }

    if (reason_cursor_ < active_reason_clause_.size()) {
        return active_reason_clause_[reason_cursor_++];
    }

    current_reason_lit_ = 0;
    active_reason_clause_.clear();
    reason_cursor_ = 0;
    return 0;
}

int InorganicSatCasEngine::cb_decide() {
    if (pending_exception_ || !pending_error_.empty()) return 0;
    if (gates_.empty()) return 0; // Defer to CaDiCaL VSIDS when purely discrete

    // With lex-leader symmetry breaking, canonical crystals put the lowest species index on the
    // lowest site indices. Gate-guided choices (e.g. "smallest ion first" for a tolerance-factor
    // lower bound) fight that order and can thrash on symmetry conflicts: 4x4x4 with a single
    // Goldschmidt gate went from >40 s to well under a second for its first 20 solutions. So
    // decide the first open site with its lowest open species instead.
    if (sym_breaker_ && sym_breaker_->num_symmetries() > 0) {
        for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
            if (is_singleton(domains_[i]) || domains_[i] == 0) continue;
            ++stats_.guided_decisions;
            return topo_.site_vars[i][min_species(domains_[i])];
        }
        return 0;
    }

    auto& caches = gate_caches_;
    for (std::size_t g = 0; g < gates_.size(); ++g) gates_[g].build_cache_into(domains_, caches[g]);

    std::size_t best_site = topo_.sites.size();
    double best_uncertainty = 1e-9;

    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        if (is_singleton(domains_[i]) || domains_[i] == 0) continue;
        double u_score = 0.0;
        for (std::size_t g = 0; g < gates_.size(); ++g) {
            u_score += gates_[g].site_uncertainty_score(caches[g], i, domains_[i]);
        }
        if (u_score > best_uncertainty) {
            best_uncertainty = u_score;
            best_site = i;
        }
    }

    if (best_site == topo_.sites.size()) return 0;

    // Pick species on `best_site` that minimizes worst-case gate residual midpoint
    SpeciesMask m = domains_[best_site];
    std::size_t best_species = min_species(m);
    double best_worst_residual = std::numeric_limits<double>::infinity();

    while (m != 0) {
        const std::size_t s = min_species(m);
        m &= (m - 1ULL);
        double worst_res = -std::numeric_limits<double>::infinity();
        for (std::size_t g = 0; g < gates_.size(); ++g) {
            const Ival r = gates_[g].eval_with_site_override(caches[g], best_site, (uint64_t{1} << s));
            worst_res = std::max(worst_res, boost::numeric::median(r));
        }
        if (worst_res < best_worst_residual) {
            best_worst_residual = worst_res;
            best_species = s;
        }
    }

    ++stats_.guided_decisions;
    return topo_.site_vars[best_site][best_species];
}

bool InorganicSatCasEngine::cb_has_external_clause(bool& is_forgettable) {
    is_forgettable = false;
    return !ext_clauses_.empty();
}

int InorganicSatCasEngine::cb_add_external_clause_lit() {
    auto& front = ext_clauses_.front();
    if (ext_cursor_ < front.size()) {
        return front[ext_cursor_++];
    }
    ext_cursor_ = 0;
    ext_clauses_.pop_front();
    return 0;
}

bool InorganicSatCasEngine::cb_check_found_model(const std::vector<int>& model) {
    if (pending_exception_ || !pending_error_.empty()) return true;  // solve() rethrows
    // Everything below reads domains_, which is built from CaDiCaL's notifications. If those ever
    // lagged, an empty domain would decode as species index 64. Check against the model itself
    for (int lit : model) {
        if (!is_site_literal(lit, topo_.max_var)) continue;
        if (!lit_is_satisfied(lit)) {
            fail_from_callback("Internal error: model literal " + std::to_string(lit) +
                               " disagrees with the propagator's view of the assignment; please report this.", true);
            return true;
        }
    }
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        if (!is_singleton(domains_[i])) {
            fail_from_callback("Internal error: site " + std::to_string(i) +
                               " has no single species in a complete model; please report this.", true);
            return true;
        }
    }
    // 1. Final exact check against symmetry & continuous interval gates
    const std::size_t snap_len = trail_.size();
    if (sym_breaker_ && sym_breaker_->num_symmetries() > 0) {
        std::vector<SymmetryForcedLit> dummy;
        if (auto p = sym_breaker_->scan_partial(domains_, dummy); p.has_value()) {
            ++stats_.leaf_symmetry_rejections;
            ext_clauses_.push_back(
                extract_minimal_core(SourceKind::SYMMETRY_PERM, *p, snap_len, std::nullopt));
            return false;
        }
    }
    for (std::size_t g = 0; g < gates_.size(); ++g) {
        if (gates_[g].eval_direct(domains_).lower() > 0.0) {
            ++stats_.leaf_gate_rejections;
            ext_clauses_.push_back(
                extract_minimal_core(SourceKind::INTERVAL_GATE, g, snap_len, std::nullopt));
            return false;
        }
    }

    // 2. Decode complete species assignment & run external CAS / PDE / ML-potential verifiers
    std::vector<std::size_t> chosen(topo_.sites.size(), 0);
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        chosen[i] = min_species(domains_[i]);
    }

    for (std::size_t o = 0; o < full_oracles_.size(); ++o) {
        const auto& oracle = full_oracles_[o];
        ++stats_.full_oracle_calls;
        // Oracles are user code (often Python): never let their exceptions unwind through
        // CaDiCaL's search. Stop the solver and rethrow from solve() instead
        std::vector<int> conflict_clause;
        try {
            conflict_clause = oracle(chosen, topo_);
        } catch (...) {
            if (!pending_exception_) pending_exception_ = std::current_exception();
            solver_.terminate();
            return true;
        }

        // Audit: symmetry-equivalent crystals must get the same verdict, or lex-leader pruning
        // (which only ever shows the oracle one representative per orbit) is unsound
        if (oracle_audit_perms_ > 0 && sym_breaker_ && sym_breaker_->num_symmetries() > 0) {
            const auto& perms = sym_breaker_->permutations();
            const std::size_t n = std::min(oracle_audit_perms_, perms.size());
            std::vector<std::size_t> img(chosen.size());
            for (std::size_t k = 0; k < n; ++k) {
                const auto& perm = perms[oracle_audit_cursor_++ % perms.size()];
                for (std::size_t i = 0; i < chosen.size(); ++i) img[i] = chosen[perm[i]];
                ++stats_.oracle_symmetry_audits;
                bool img_rejected = false;
                try {
                    img_rejected = !oracle(img, topo_).empty();
                } catch (...) {
                    if (!pending_exception_) pending_exception_ = std::current_exception();
                    solver_.terminate();
                    return true;
                }
                if (img_rejected != !conflict_clause.empty()) {
                    fail_from_callback(
                        "Full-model oracle " + std::to_string(o) + " is not symmetry-invariant: it " +
                        (conflict_clause.empty() ? "accepts" : "rejects") + " a crystal but " +
                        (conflict_clause.empty() ? "rejects" : "accepts") + " a symmetry-equivalent "
                        "image of it. Make the oracle depend only on symmetry-invariant quantities, or "
                        "disable symmetry breaking.", true);
                    return true;
                }
            }
        }

        if (!conflict_clause.empty()) {
            // The clause must be violated by the current model, or CaDiCaL cannot use it to
            // move away from this candidate
            for (int lit : conflict_clause) {
                if (!is_site_literal(lit, topo_.max_var)) {
                    fail_from_callback("Oracle " + std::to_string(o) + " returned literal " +
                                       std::to_string(lit) + ", which is not a site variable.", false);
                    return true;
                }
                if (!lit_is_falsified(lit)) {
                    fail_from_callback("Oracle " + std::to_string(o) + " returned literal " +
                                       std::to_string(lit) + ", which is true in the rejected crystal; "
                                       "conflict clauses must only contain literals the crystal "
                                       "violates (typically -site_var(i, chosen[i])).", false);
                    return true;
                }
            }
            ext_clauses_.push_back(std::move(conflict_clause));
            return false;
        }
    }
    return true;
}

std::vector<int> InorganicSatCasEngine::extract_minimal_core(
    SourceKind kind,
    std::size_t source_idx,
    std::size_t trail_limit,
    std::optional<int> assumed_false_lit) const {

    // Combine root fixed literals + decision trail prefix [0 .. trail_limit)
    std::vector<int> candidates = fixed_root_lits_;
    const std::size_t cap = std::min(trail_limit, trail_.size());
    candidates.reserve(candidates.size() + cap);
    for (std::size_t idx = 0; idx < cap; ++idx) {
        candidates.push_back(trail_[idx].lit);
    }

    std::vector<bool> keep(candidates.size(), true);
    std::vector<SpeciesMask> base_full(topo_.sites.size());
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        base_full[i] = full_mask(topo_.sublattices[topo_.sites[i].sublattice_id].species.size());
    }

    std::vector<SpeciesMask> test_dom(base_full.size());
    auto still_violates = [&](const std::vector<bool>& mask) {
        std::copy(base_full.begin(), base_full.end(), test_dom.begin());
        for (std::size_t k = 0; k < candidates.size(); ++k) {
            if (mask[k]) apply_lit_to_mask(candidates[k], topo_, test_dom);
        }
        if (assumed_false_lit.has_value()) {
            // Test assuming the negation of `propagated_lit` (-propagated_lit) holds
            apply_lit_to_mask(-(*assumed_false_lit), topo_, test_dom);
        }
        if (kind == SourceKind::INTERVAL_GATE) {
            return gates_[source_idx].eval_direct(test_dom).lower() > 0.0;
        }
        return sym_breaker_->perm_violated(source_idx, test_dom);
    };

    // Backward deletion MUS loop: strips 30+ trail literals down to 2-3 physical culprits
    for (std::size_t k = candidates.size(); k-- > 0;) {
        keep[k] = false;
        if (!still_violates(keep)) {
            keep[k] = true;
        }
    }

    std::vector<int> negated_culprits;
    negated_culprits.reserve(candidates.size());
    for (std::size_t k = 0; k < candidates.size(); ++k) {
        if (keep[k]) negated_culprits.push_back(-candidates[k]);
    }
    return negated_culprits;
}

std::vector<SolvedCrystal> InorganicSatCasEngine::solve(std::size_t max_solutions) {
    const BusyScope busy(busy_, "solve");
    std::vector<SolvedCrystal> results;
    if (!invariance_checked_) check_constraint_invariance();
    budget_exhausted_ = false;
    dirty_since_last_prop_ = true;  // Constraints may have been added since the last call

    struct TerminatorScope {  // Disconnects on every exit path, including exceptions
        CaDiCaL::Solver* solver = nullptr;
        ~TerminatorScope() { if (solver) solver->disconnect_terminator(); }
    } terminator_scope;
    if (time_limit_s_ > 0.0) {
        deadline_.deadline = std::chrono::steady_clock::now() +
                             std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                                 std::chrono::duration<double>(time_limit_s_));
        solver_.connect_terminator(&deadline_);
        terminator_scope.solver = &solver_;
    }

    while (results.size() < max_solutions) {
        // CaDiCaL polls the terminator only during search; easy instances can return many
        // solutions without ever polling, so check the deadline between solutions too
        if (time_limit_s_ > 0.0 && deadline_.terminate()) {
            budget_exhausted_ = true;
            break;
        }
        if (conflict_limit_ > 0) solver_.limit("conflicts", conflict_limit_);
        const int status = solver_.solve();
        if (pending_exception_) {
            std::exception_ptr e = pending_exception_;
            pending_exception_ = nullptr;
            std::rethrow_exception(e);
        }
        if (!pending_error_.empty()) {
            std::string msg = std::move(pending_error_);
            pending_error_.clear();
            if (pending_error_is_logic_) throw std::logic_error(msg);
            throw std::invalid_argument(msg);
        }
        if (status == 0) {  // UNKNOWN: a budget (time or conflicts) stopped the search
            budget_exhausted_ = true;
            break;
        }
        if (status != 10) break;
        SolvedCrystal sol;
        sol.species_per_site.resize(topo_.sites.size());
        sol.symbols_per_site.resize(topo_.sites.size());

        std::vector<SpeciesMask> final_dom(topo_.sites.size());
        std::vector<int> blocking_clause;
        blocking_clause.reserve(topo_.sites.size());

        for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
            const auto& sub = topo_.sublattices[topo_.sites[i].sublattice_id];
            for (std::size_t s = 0; s < sub.species.size(); ++s) {
                const int v = topo_.site_vars[i][s];
                if (solver_.val(v) > 0) {
                    sol.species_per_site[i] = s;
                    sol.symbols_per_site[i] = sub.species[s].symbol;
                    final_dom[i] = (uint64_t{1} << s);
                    blocking_clause.push_back(-v);
                    break;
                }
            }
        }

        for (const auto& gate : gates_) {
            sol.gate_values[gate.name()] = boost::numeric::median(gate.eval_direct(final_dom));
        }
        results.push_back(std::move(sol));

        // Block exact solution to enumerate next distinct canonical crystal
        for (int lit : blocking_clause) solver_.add(lit);
        solver_.add(0);
    }
    return results;
}

} // namespace mat_sat_cas