// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#include "mat_sat_cas/symmetry_breaker.hpp"
#include <spglib.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <cstdint>
#include <set>
#include <stdexcept>
#include <vector>

namespace mat_sat_cas {

SpaceGroupSymmetryBreaker::SpaceGroupSymmetryBreaker(const CrystalTopology& topo, double symprec)
    : topo_(topo) {

    if (!std::isfinite(symprec) || symprec <= 0.0) {
        throw std::invalid_argument("symprec must be finite and > 0 (Angstrom).");
    }

    // Only true crystallographic sites go to spglib. A virtual knob site would act as a
    // unique atom at its coordinate and destroy every supercell translation.
    std::vector<std::size_t> spatial_sites;
    spatial_sites.reserve(topo_.sites.size());
    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {
        if (topo_.sublattices[topo_.sites[i].sublattice_id].is_spatial) {
            spatial_sites.push_back(i);
        }
    }

    const int n_spatial = static_cast<int>(spatial_sites.size());
    if (n_spatial == 0) return;

    // IMPORTANT: spglib expects column vectors L_col[i][j] = L_row[j][i]
    double lattice_col[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            lattice_col[i][j] = topo_.lattice_matrix[j][i];
        }
    }

    auto positions = std::make_unique<double[][3]>(n_spatial);
    std::vector<int> types(n_spatial);
    for (int a = 0; a < n_spatial; ++a) {
        const auto& site = topo_.sites[spatial_sites[a]];
        positions[a][0] = site.frac_coords[0];
        positions[a][1] = site.frac_coords[1];
        positions[a][2] = site.frac_coords[2];
        // Sites on the same configurable Wyckoff sublattice share identical parent symmetry type
        types[a] = static_cast<int>(site.sublattice_id) + 1;
    }

    const std::unique_ptr<SpglibDataset, decltype(&spg_free_dataset)> dataset(
        spg_get_dataset(lattice_col, positions.get(), types.data(), n_spatial, symprec), &spg_free_dataset);
    if (!dataset) {
        // Failing open (no symmetry) would be sound but silently slow; the caller asked for it
        throw std::runtime_error("spglib could not determine the space group (degenerate lattice or "
                                 "overlapping sites?); fix the structure or skip symmetry breaking.");
    }

    spacegroup_number_ = dataset->spacegroup_number;
    intl_symbol_ = dataset->international_symbol;

    const std::size_t n_total = topo_.sites.size();
    // Distinct ops may induce the same site permutation (e.g. on a 2x2x2 grid a mirror is a
    // pure translation), so dedupe on the permutation rather than counting spglib ops
    std::set<std::vector<std::size_t>> unique_perms;
    for (int op = 0; op < dataset->n_operations; ++op) {
        // Identity start: non-spatial sites stay fixed (perm[v] == v)
        std::vector<std::size_t> perm(n_total);
        for (std::size_t k = 0; k < n_total; ++k) perm[k] = k;
        bool valid_bijection = true;
        std::vector<bool> used(n_spatial, false);

        for (int a = 0; a < n_spatial; ++a) {
            double mapped[3]{};
            for (int d = 0; d < 3; ++d) {
                mapped[d] = dataset->rotations[op][d][0] * positions[a][0]
                          + dataset->rotations[op][d][1] * positions[a][1]
                          + dataset->rotations[op][d][2] * positions[a][2]
                          + dataset->translations[op][d];
                mapped[d] -= std::floor(mapped[d]);
            }

            // Match the image to exactly one periodic site on the same sublattice. Distances are
            // Cartesian (symprec is in Angstrom); fractional distances would scale with cell size
            int matched = -1;
            bool ambiguous = false;
            for (int b = 0; b < n_spatial; ++b) {
                if (types[b] != types[a]) continue;
                double df[3];
                for (int d = 0; d < 3; ++d) {
                    df[d] = mapped[d] - positions[b][d];
                    df[d] -= std::round(df[d]); // Minimum-image periodic wrap
                }
                double d2 = 0.0;
                for (int r = 0; r < 3; ++r) {
                    const double c = lattice_col[r][0] * df[0] + lattice_col[r][1] * df[1] + lattice_col[r][2] * df[2];
                    d2 += c * c;
                }
                if (std::sqrt(d2) < symprec * 2.5) {
                    if (matched >= 0) { ambiguous = true; break; }
                    matched = b;
                }
            }
            if (ambiguous || matched < 0 || used[matched]) {
                valid_bijection = false;
                break;
            }
            used[matched] = true;
            perm[spatial_sites[a]] = spatial_sites[matched];
        }

        if (!valid_bijection) continue;

        // Skip the trivial identity operation pi[i] == i
        bool is_identity = true;
        for (std::size_t k = 0; k < n_total; ++k) {
            if (perm[k] != k) { is_identity = false; break; }
        }
        if (!is_identity) unique_perms.insert(std::move(perm));
    }

    perms_.assign(unique_perms.begin(), unique_perms.end());
}

bool SpaceGroupSymmetryBreaker::perm_violated(
    std::size_t perm_idx, std::span<const SpeciesMask> domains) const noexcept {

    const auto& perm = perms_[perm_idx];
    for (std::size_t i = 0; i < perm.size(); ++i) {
        const std::size_t j = perm[i];
        if (domains[i] == 0 || domains[j] == 0) return true;
        if (i == j) continue;

        const std::size_t lo_i = min_species(domains[i]);
        const std::size_t hi_i = max_species(domains[i]);
        const std::size_t lo_j = min_species(domains[j]);
        const std::size_t hi_j = max_species(domains[j]);

        if (hi_i < lo_j) return false; // Guaranteed c[i] < c[pi[i]]: satisfied
        if (is_singleton(domains[i]) && is_singleton(domains[j]) && lo_i == lo_j) {
            continue; // Fixed equality prefix: keep scanning
        }
        // First undecided or unequal index i*: violated iff even min(c[i*]) > max(c[pi[i*]])
        return (lo_i > hi_j);
    }
    return false;
}

std::optional<std::size_t> SpaceGroupSymmetryBreaker::scan_partial(
    std::span<const SpeciesMask> domains,
    std::vector<SymmetryForcedLit>& out_propagations) const {

    for (std::size_t p = 0; p < perms_.size(); ++p) {
        const auto& perm = perms_[p];
        for (std::size_t i = 0; i < perm.size(); ++i) {
            const std::size_t j = perm[i];
            if (i == j) continue;

            const SpeciesMask di = domains[i];
            const SpeciesMask dj = domains[j];
            if (di == 0 || dj == 0) return p;

            const std::size_t lo_i = min_species(di);
            const std::size_t hi_i = max_species(di);
            const std::size_t lo_j = min_species(dj);
            const std::size_t hi_j = max_species(dj);

            // 1. Strictly satisfied (c[i] < c[j] guaranteed)
            if (hi_i < lo_j) break;

            // 2. Both fixed to the identical species: advance along equality prefix
            if (is_singleton(di) && is_singleton(dj) && lo_i == lo_j) continue;

            // 3. First non-fixed-equal index i*:
            if (lo_i > hi_j) {
                return p; // Immediate 3D symmetry conflict!
            }

            // 4. Symmetry Unit Propagation at critical frontier i*:
            // Since all earlier indices are fixed-equal, we MUST keep c[i] <= c[j]:
            //   - Any species s in di with s > hi_j is illegal -> force ~var(i, s)
            //   - Any species s in dj with s < lo_i is illegal -> force ~var(j, s)
            SpeciesMask m_i = di;
            while (m_i != 0) {
                const std::size_t s = min_species(m_i);
                if (s > hi_j) {
                    out_propagations.push_back({-topo_.site_vars[i][s], p});
                }
                m_i &= (m_i - 1ULL);
            }
            SpeciesMask m_j = dj;
            while (m_j != 0) {
                const std::size_t s = min_species(m_j);
                if (s < lo_i) {
                    out_propagations.push_back({-topo_.site_vars[j][s], p});
                }
                m_j &= (m_j - 1ULL);
            }
            // Cannot propagate past an unfixed frontier index i*
            break;
        }
    }
    return std::nullopt;
}

void SpaceGroupSymmetryBreaker::init_scan_state(LexScanState& st) const {
    const std::size_t n_perms = perms_.size();
    st.pos.assign(n_perms, 0);
    st.satisfied.assign(n_perms, 0);
    st.undo.clear();
    st.n_sites = topo_.sites.size();
    st.watch.assign(st.n_sites, {});
    st.watched_bits.assign((n_perms * st.n_sites + 63) / 64, 0);
    st.dirty_flag.assign(n_perms, 0);
    st.dirty_list.clear();
    st.full_rescan = true;
}

void SpaceGroupSymmetryBreaker::backtrack_scan_state(LexScanState& st, std::size_t level) {
    while (!st.undo.empty() && st.undo.back().level > level) {
        const auto& u = st.undo.back();
        st.pos[u.perm] = u.old_pos;
        st.satisfied[u.perm] = u.old_satisfied;
        st.undo.pop_back();
    }
    st.full_rescan = true;
}

void SpaceGroupSymmetryBreaker::mark_site_changed(LexScanState& st, std::size_t site) {
    if (st.full_rescan || site >= st.watch.size()) return;
    for (std::uint32_t p : st.watch[site]) {
        if (!st.dirty_flag[p] && !st.satisfied[p]) {
            st.dirty_flag[p] = 1;
            st.dirty_list.push_back(p);
        }
    }
}

std::optional<std::size_t> SpaceGroupSymmetryBreaker::scan_incremental(
    std::span<const SpeciesMask> domains,
    LexScanState& st,
    std::size_t level,
    std::vector<SymmetryForcedLit>& out_propagations) const {

    const auto watch_site = [&st](std::size_t p, std::size_t site) {
        const std::size_t bit = p * st.n_sites + site;
        std::uint64_t& word = st.watched_bits[bit / 64];
        const std::uint64_t mask = std::uint64_t{1} << (bit % 64);
        if (!(word & mask)) {
            word |= mask;
            st.watch[site].push_back(static_cast<std::uint32_t>(p));
        }
    };

    // Scans permutation p from its frontier; returns true on conflict
    const auto process = [&](std::size_t p) -> bool {
        const auto& perm = perms_[p];
        const std::size_t start = st.pos[p];
        std::size_t i = start;
        bool satisfied = false;
        bool conflict = false;

        for (; i < perm.size(); ++i) {
            const std::size_t j = perm[i];
            if (i == j) continue;
            const SpeciesMask di = domains[i];
            const SpeciesMask dj = domains[j];
            if (di == 0 || dj == 0) { conflict = true; break; }

            const std::size_t lo_i = min_species(di);
            const std::size_t hi_i = max_species(di);
            const std::size_t lo_j = min_species(dj);
            const std::size_t hi_j = max_species(dj);

            if (hi_i < lo_j) { satisfied = true; break; }                          // Strictly satisfied
            if (is_singleton(di) && is_singleton(dj) && lo_i == lo_j) continue;  // Fixed-equal prefix
            if (lo_i > hi_j) { conflict = true; break; }                          // Violated

            // Frontier propagation (identical to scan_partial)
            SpeciesMask m_i = di;
            while (m_i != 0) {
                const std::size_t s = min_species(m_i);
                if (s > hi_j) out_propagations.push_back({-topo_.site_vars[i][s], p});
                m_i &= (m_i - 1ULL);
            }
            SpeciesMask m_j = dj;
            while (m_j != 0) {
                const std::size_t s = min_species(m_j);
                if (s < lo_i) out_propagations.push_back({-topo_.site_vars[j][s], p});
                m_j &= (m_j - 1ULL);
            }
            watch_site(p, i);
            watch_site(p, j);
            break;
        }
        if (i == perm.size()) satisfied = true;  // c == c o pi on every index

        if (i != start || satisfied) {
            st.undo.push_back({level, p, start, st.satisfied[p]});
            st.pos[p] = i;
            if (satisfied) st.satisfied[p] = 1;
        }
        return conflict;
    };

    if (st.full_rescan) {
        st.full_rescan = false;
        for (std::uint32_t p : st.dirty_list) st.dirty_flag[p] = 0;
        st.dirty_list.clear();
        for (std::size_t p = 0; p < perms_.size(); ++p) {
            if (st.satisfied[p]) continue;
            if (process(p)) {
                st.full_rescan = true;  // Unscanned permutations remain: rescan all next time
                return p;
            }
        }
        return std::nullopt;
    }

    while (!st.dirty_list.empty()) {
        const std::uint32_t p = st.dirty_list.back();
        st.dirty_list.pop_back();
        st.dirty_flag[p] = 0;
        if (st.satisfied[p]) continue;
        if (process(p)) {
            st.full_rescan = true;  // Conservative: CaDiCaL will backtrack anyway
            return p;
        }
    }
    return std::nullopt;
}

} // namespace mat_sat_cas