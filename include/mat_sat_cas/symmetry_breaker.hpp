// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#pragma once
#include "mat_sat_cas/types.hpp"
#include <optional>
#include <vector>

namespace mat_sat_cas {

struct SymmetryForcedLit {
    int propagated_lit;
    std::size_t perm_idx;
};

// Backtrackable per-permutation progress for incremental, watched lex-leader scanning.
//   * pos[p]: every index before it is fixed-equal (c[i] == c[pi[i]] decided), so a scan resumes
//     there instead of at 0
//   * satisfied[p]: c <=_lex c o pi already holds strictly (or with equality throughout)
// Both only ever become true as domains shrink; they are recorded per decision level and undone
// on backtrack. Between backtracks a permutation is rescanned only when one of the two sites at
// its frontier (pos[p] and pi[pos[p]]) changes, because only the frontier comparison can produce a
// conflict, a propagation or "satisfied". After a backtrack every permutation is rescanned once,
// which re-derives propagations CaDiCaL dropped from its queue.
struct LexScanState {
    std::vector<std::size_t> pos;
    std::vector<char> satisfied;
    struct Undo {
        std::size_t level;
        std::size_t perm;
        std::size_t old_pos;
        char old_satisfied;
    };
    std::vector<Undo> undo;

    std::size_t n_sites = 0;
    std::vector<std::vector<std::uint32_t>> watch;  // site -> permutations watching it (lazy)
    std::vector<std::uint64_t> watched_bits;        // dedupe for watch: bit p * n_sites + site
    std::vector<char> dirty_flag;
    std::vector<std::uint32_t> dirty_list;
    bool full_rescan = true;
};

class SpaceGroupSymmetryBreaker {
public:
    SpaceGroupSymmetryBreaker(const CrystalTopology& topo, double symprec = 1e-3);

    [[nodiscard]] int spacegroup_number() const noexcept { return spacegroup_number_; }
    [[nodiscard]] const std::string& international_symbol() const noexcept { return intl_symbol_; }
    [[nodiscard]] std::size_t num_symmetries() const noexcept { return perms_.size(); }
    [[nodiscard]] const std::vector<std::vector<std::size_t>>& permutations() const noexcept {
        return perms_;
    }

    // Checks if permutation `perm_idx` is strictly violated (> lex) under `domains`
    [[nodiscard]] bool perm_violated(
        std::size_t perm_idx, std::span<const SpeciesMask> domains) const noexcept;

    // Scans all non-identity space-group permutations:
    // - Returns a conflict perm_idx if partial state is provably non-canonical
    // - Populates `out_propagations` with any unit literals forced to preserve <=_lex
    [[nodiscard]] std::optional<std::size_t> scan_partial(
        std::span<const SpeciesMask> domains,
        std::vector<SymmetryForcedLit>& out_propagations) const;

    void init_scan_state(LexScanState& st) const;

    // Same semantics as scan_partial, but resumes from and updates `st`; changes are recorded at
    // decision level `level` and rolled back by backtrack_scan_state
    [[nodiscard]] std::optional<std::size_t> scan_incremental(
        std::span<const SpeciesMask> domains,
        LexScanState& st,
        std::size_t level,
        std::vector<SymmetryForcedLit>& out_propagations) const;

    static void backtrack_scan_state(LexScanState& st, std::size_t level);

    // A site's domain changed: queue the permutations watching it
    static void mark_site_changed(LexScanState& st, std::size_t site);

private:
    const CrystalTopology& topo_;
    int spacegroup_number_ = 1;
    std::string intl_symbol_ = "P1";
    // Each entry is a non-identity site permutation pi: site i -> pi[i]
    std::vector<std::vector<std::size_t>> perms_;
};

} // namespace mat_sat_cas