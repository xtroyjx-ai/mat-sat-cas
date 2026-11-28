# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Independent pure-Python reference for the hard-coded counts in test_equivalence.cpp.

Recomputes (non-identity site permutations, valid configurations, symmetry orbits) per case
without spglib: the space group is enumerated directly as signed axis permutations that
preserve the supercell metric, combined with translations on a fine grid. Takes ~10 s.

    python3 tests/reference_counts.py
"""
import itertools
import math
from fractions import Fraction as F

A = 3.96
CUT = 4.05
R = [0.645, 0.605, 0.720, 0.720]  # Fe3+, Ti4+, Mg2+, Zr4+ (Shannon 1976, CN6)
Q = [3, 4, 2, 4]
ZR = 3
TOL = [0.000, 0.008]  # ModeA, ModeB


def sites_for(n):
    return [tuple(F(2 * i + 1, 2 * n[d]) for d, i in enumerate(c))
            for c in itertools.product(*[range(k) for k in n])]


def neighbors(sites, n):
    out = []
    for i, s in enumerate(sites):
        row = []
        for j, t in enumerate(sites):
            if i == j:
                continue
            d2 = 0.0
            for d in range(3):
                df = float(s[d] - t[d])
                df -= round(df)
                d2 += (df * n[d] * A) ** 2
            if math.sqrt(d2) < CUT:
                row.append(j)
        out.append(row)
    return out


def site_permutations(sites, n):
    idx = {s: i for i, s in enumerate(sites)}
    perms = set()
    for sig in itertools.permutations(range(3)):
        if any(n[sig[k]] != n[k] for k in range(3)):
            continue  # Axis swap must preserve the supercell metric
        for sg in itertools.product([1, -1], repeat=3):
            grids = [[F(k, 6 * n[d]) for k in range(6 * n[d])] for d in range(3)]
            for t in itertools.product(*grids):
                p = []
                for s in sites:
                    m = tuple((sg[k] * s[sig[k]] + t[k]) % 1 for k in range(3))
                    if m not in idx:
                        break
                    p.append(idx[m])
                else:
                    perms.add(tuple(p))
    perms.discard(tuple(range(len(sites))))
    return perms


def goldschmidt(cfg, tol):
    r_avg = sum(R[c] for c in cfg) / len(cfg)
    return 0.945 - tol - 2.78 / (math.sqrt(2) * (r_avg + 1.40))


def zr_free(cfg, _tol):
    return (sum(c == ZR for c in cfg) / len(cfg)) ** 0.25


def zr_present(cfg, _tol):
    f = sum(c == ZR for c in cfg) / len(cfg)
    return -2.1 - (math.log(f) if f > 0 else -math.inf)


def run(n, gate):
    sites = sites_for(n)
    nb = neighbors(sites, n)
    perms = site_permutations(sites, n)
    count = len(sites)
    valid = []
    for cfg in itertools.product(range(4), repeat=count):
        if sum(Q[c] for c in cfg) != 3 * count:
            continue
        if any(cfg[i] == ZR and cfg[j] == ZR for i in range(count) for j in nb[i]):
            continue
        for mode in (0, 1):
            if gate(cfg, TOL[mode]) <= 0:
                valid.append(cfg + (mode,))
    group = list(perms) + [tuple(range(count))]
    orbits = {min(tuple(v[p[i]] for i in range(count)) + (v[count],) for p in group)
              for v in valid}
    return len(perms), len(valid), len(orbits)


if __name__ == "__main__":
    for label, n, gate in [
        ("cubic 2x2x2, Goldschmidt", (2, 2, 2), goldschmidt),
        ("tetragonal 3x3x1, Goldschmidt", (3, 3, 1), goldschmidt),
        ("cubic 2x2x2, Zr-free POW_REAL", (2, 2, 2), zr_free),
        ("cubic 2x2x2, Zr-present LOG at 0", (2, 2, 2), zr_present),
    ]:
        print(f"{label}: perms, valid, orbits = {run(n, gate)}")
