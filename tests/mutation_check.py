# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""Mutation check: deliberately break the engine and confirm the test suite notices.

Each mutation is a small source edit modelling a realistic bug. For every mutation the script
applies it, rebuilds the test targets and runs the suites (interval VM, guards, equivalence,
quick large-cell cases, randomized differential, native stiffness oracle). The verdict is "KILLED"
if any suite fails (good) or "SURVIV" if all pass (a gap in the tests).

Mutants run in parallel in isolated worker trees (<build>/mutation_workers/wN, each a copy of the
sources with its own build directory). The real source tree is never modified, so a crash, kill
or OOM cannot leave your sources mutated, and you can keep editing while it runs. Worker trees
persist between runs and are re-synced (only changed files), so later runs build incrementally.
The unmutated code must pass every test in a worker first, otherwise the run aborts.

Defaults: up to 4 workers, ~2 GB of free memory per concurrent compile job; test processes run
under a 4 GB address-space limit.

    python3 tests/mutation_check.py [--build build/rel] [--seeds 200] [--only NAME]
                                    [--start-at NAME] [--workers N] [--jobs N]

Not included on purpose (behaviourally equivalent, so no test can kill them):
  * treating a numeric coefficient within 1e-20 of -1 as exact -1: user literals reach the
    compiler as opaque symbols and are folded exactly, so only SymEngine-made coefficients (the
    parser's -1, Jacobian terms used for branching heuristics) take that path
  * not setting dirty_since_last_prop_ when a gate or partial checker is added, or on entry to
    solve(): CaDiCaL backtracks to level 0 after every solve, which already marks the state
    dirty, so these assignments are defence in depth ("a gate added between solve() calls
    prunes the next call" in test_guards covers the behaviour)
  * removing the internal-invariant checks in cb_add_reason_clause_lit and cb_check_found_model
    (lazy reasons and the model agree with the propagator's view): they never fire on correct
    code, which is the point; the full suites run with them active
  * removing the leaf gate check in cb_check_found_model. Propagation
already rejects every bad completion before the leaf, so that mutant is behaviourally
equivalent and no test can kill it; leaf_gate_rejections == 0 in test_equivalence documents
that fact instead.
"""
import argparse
import concurrent.futures
import os
import pathlib
import queue
import re
import shutil
import subprocess
import sys
import threading
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
ENGINE = "src/engine.cpp"
VM = "src/sym_interval_vm.cpp"
SYM = "src/symmetry_breaker.cpp"
TYPES = "include/mat_sat_cas/types.hpp"
STIFF = "src/stiffness_oracle.cpp"

OLD_LOG = """            case OpCode::LOG: {
                const IvalFast pos_arg(std::max(1e-15, stack[sp - 1].lower()),
                                       std::max(1e-15, stack[sp - 1].upper()));
                stack[sp - 1] = log(pos_arg);
                break;
            }
"""

# (name, [(file, old, new), ...]); `old` must occur exactly once. A `new` of None means
# "replace the block from `old` up to the next case label" (used for whole-opcode swaps).
MUTATIONS = [
    ("bug #1: virtual knob passed to spglib", [
        (SYM, "if (topo_.sublattices[topo_.sites[i].sublattice_id].is_spatial) {", "if (true) {"),
    ]),
    ("bug #2: old 1e-15 LOG clamp + exp/log power path", [
        (VM, "if (SymEngine::is_a_Number(*exp)) {", "if (false) {"),
        (VM, "            case OpCode::LOG: {", None),
    ]),
    ("folded constants enclosed as rounded points, not verified intervals", [
        (VM, """            if (const auto value = exact_constant(node); !value.is_null()) {
                constants_.push_back(enclose_number(value));""", """            if (const auto value = exact_constant(node); !value.is_null()) {
                constants_.push_back(IvalFast(SymEngine::eval_double(*value)));"""),
    ]),
    ("transcendental ulp-widening removed", [
        (TYPES, "inline constexpr int kTranscUlps = 4;", "inline constexpr int kTranscUlps = 0;"),
    ]),
    ("transcendental over-widening (loose enclosures)", [
        (TYPES, "inline constexpr int kTranscUlps = 4;", "inline constexpr int kTranscUlps = 1000;"),
    ]),
    ("old Boost mode-switching rounding policy (GCC CSE hazard)", [
        (TYPES, "    boost::numeric::interval_lib::save_state_nothing<UpwardOnlyRounding>,",
         "    boost::numeric::interval_lib::save_state<boost::numeric::interval_lib::rounded_transc_std<double>>,"),
    ]),
    ("scale_factor 1/N as a rounded point (audit M-01)", [
        (VM, "        : IvalFast(1.0, 1.0) / IvalFast(static_cast<double>(sub.site_indices.size()));",
         "        : IvalFast(1.0 / static_cast<double>(sub.site_indices.size()));"),
    ]),
    ("eval_direct without round-upward scope", [
        (VM, """    RoundUpwardScope rounding;
    std::array<IvalFast, kMaxGateObservables> vals{};""", """    std::array<IvalFast, kMaxGateObservables> vals{};"""),
    ]),
    ("SQRT clamps out-of-domain operands to 0 (audit M-02)", [
        (VM, "stack[sp - 1] = (arg.lower() >= 0.0) ? sqrt(arg) : whole_line();",
         "stack[sp - 1] = sqrt(IvalFast(std::max(0.0, arg.lower()), std::max(0.0, arg.upper())));"),
    ]),
    ("POW_REAL clamps zero endpoint", [
        (VM, "out_lo = (lo == 0.0) ? 0.0 : pt_pow(lo).lower();", "out_lo = pt_pow(std::max(lo, 1e-15)).lower();"),
    ]),
    ("LOG fails open at exactly 0 (found by random test)", [
        (VM, "stack[sp - 1] = IvalFast(-kInf, -kInf);", "stack[sp - 1] = whole_line();"),
    ]),
    ("DIV across zero returns a finite box", [
        (VM, "stack[sp - 2] = whole_line();", "stack[sp - 2] = IvalFast(-1e-3, 1e-3);"),
    ]),
    ("probe prunes near-feasible species", [
        (ENGINE, "if (probe.lower() > 0.0) {", "if (probe.lower() > -0.002) {"),
    ]),
    ("subtree conflict fires too early", [
        (ENGINE, "if (base_res.lower() > 0.0) {", "if (base_res.lower() > -0.002) {"),
    ]),
    ("per-species probe disabled (weaker pruning)", [
        (ENGINE, "if (probe.lower() > 0.0) {", "if (false) {"),
    ]),
    ("subtree conflict disabled (weaker pruning)", [
        (ENGINE, "if (base_res.lower() > 0.0) {", "if (false) {"),
    ]),
    ("over-general conflict/reason clauses", [
        (ENGINE, """        if (!still_violates(keep)) {
            keep[k] = true;
        }""", """        if (k == 0 && !still_violates(keep)) {
            keep[k] = true;
        }"""),
    ]),
    ("lex propagation in wrong direction", [
        (SYM, "if (s < lo_i) out_propagations.push_back({-topo_.site_vars[j][s], p});",
         "if (s <= lo_i) out_propagations.push_back({-topo_.site_vars[j][s], p});"),
    ]),
    ("lex frontier propagation disabled (weaker pruning)", [
        (SYM, "if (s > hi_j) out_propagations.push_back({-topo_.site_vars[i][s], p});", "(void)hi_j;"),
        (SYM, "if (s < lo_i) out_propagations.push_back({-topo_.site_vars[j][s], p});", "(void)lo_i;"),
    ]),
    ("spglib match index used as site index", [
        (SYM, "perm[spatial_sites[a]] = spatial_sites[matched];", "perm[spatial_sites[a]] = static_cast<std::size_t>(matched);"),
    ]),
    ("pair-lock invariance check skipped", [
        (ENGINE, "    if (!invariance_checked_) check_constraint_invariance();\n", ""),
    ]),
    ("oracle clause validation skipped", [
        (ENGINE, "                if (!lit_is_falsified(lit)) {", "                if (false) {"),
    ]),
    ("oracle symmetry audit never compares verdicts", [
        (ENGINE, "if (img_rejected != !conflict_clause.empty()) {", "if (false) {"),
    ]),
    ("gate-guided decisions fight lex-leader (perf regression)", [
        (ENGINE, """    if (sym_breaker_ && sym_breaker_->num_symmetries() > 0) {
        for (std::size_t i = 0; i < topo_.sites.size(); ++i) {""", """    if (false) {
        for (std::size_t i = 0; i < topo_.sites.size(); ++i) {"""),
    ]),
    ("pair-lock rule evaluated in one order only (audit M-06)", [
        (ENGINE, """                    if (!lock.allowed(sub_i.species[si], sub_j.species[sj], edge.distance_A) ||
                        !lock.allowed(sub_j.species[sj], sub_i.species[si], edge.distance_A)) {""",
         """                    if (!lock.allowed(sub_i.species[si], sub_j.species[sj], edge.distance_A)) {"""),
    ]),
    ("self-image bonds ignored by pair locks (audit M-06)", [
        (ENGINE, "            if (j == i) {\n                for (std::size_t s = 0;", "            if (j == i) { continue;\n                for (std::size_t s = 0;"),
    ]),
    ("lock added after solve() not re-checked (audit M-06)", [
        (ENGINE, "    invariance_checked_ = false;\n    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {\n        const auto& sub_i",
         "    for (std::size_t i = 0; i < topo_.sites.size(); ++i) {\n        const auto& sub_i"),
    ]),
    ("topology validation skipped (audit S-03)", [
        (ENGINE, "    validate_topology(topo_);\n", ""),
    ]),
    ("incremental lex scan never undone on backtrack", [
        (ENGINE, "    if (sym_breaker_) SpaceGroupSymmetryBreaker::backtrack_scan_state(lex_state_, new_level);\n", ""),
    ]),
    ("incremental lex scan resumes past the frontier", [
        (SYM, """        if (i != start || satisfied) {
            st.undo.push_back({level, p, start, st.satisfied[p]});
            st.pos[p] = i;""", """        if (true) {
            st.undo.push_back({level, p, start, st.satisfied[p]});
            st.pos[p] = satisfied ? i : std::min(i + 1, perm.size() - 1);"""),
    ]),
    ("partial stiffness check fills undecided sites pessimistically (unsound)", [
        (STIFF, "            open[k] = 0;\n            any_fixed = true;",
         "            open[k] = 0;\n            any_fixed = true;\n        } else if (d != 0) {\n            local[k] = min_species(d);\n            open[k] = 0;"),
    ]),
    ("partial stiffness clause omits the knob", [
        (STIFF, """    clause.push_back(-topo.site_vars[knob_site_][knob_species]);
    return clause;""", """    return clause;"""),
    ]),
    ("native stiffness ignores phase relaxation", [
        (STIFF, "for (int a = 0; a < 3; ++a) rho[a] = std::max(0.0, c[a] - relax[a]);",
         "for (int a = 0; a < 3; ++a) rho[a] = std::max(0.0, c[a] - 0.0 * relax[a]);"),
    ]),
    ("NaN laundered into a bound by clamp_range (audit #2 M-01)", [
        (VM, "    if (std::isnan(v.lower()) || std::isnan(v.upper())) return whole_line();\n", ""),
    ]),
    ("first (not longest) sublattice prefix match (audit #2 M-04)", [
        (VM, "if (tag.size() > best_len && rest.size() > tag.size() && rest.rfind(tag, 0) == 0) {",
         "if (best_len == 0 && rest.size() > tag.size() && rest.rfind(tag, 0) == 0) {"),
    ]),
    ("literals visible to SymEngine again (parse-time folding DoS, audit #2 S-05)", [
        (VM, "    const std::string opaque = literals_to_symbols(rational, literals);",
         "    const std::string opaque = rational;"),
    ]),
    ("POW_REAL exponent index taken after compiling the base", [
        (VM, "                out.push_back({OpCode::POW_REAL, exp_index, 0});",
         "                out.push_back({OpCode::POW_REAL, constants_.size() - 1, 0});"),
    ]),
    ("INT_MIN accepted as a site literal (audit #2 S-01)", [
        (ENGINE, "    return lit != 0 && lit != std::numeric_limits<int>::min() && std::abs(lit) <= max_var;",
         "    return lit != 0 && std::abs(lit) <= max_var;"),
    ]),
    ("one-sided neighbour edges skipped by pair locks (audit #2 M-04)", [
        (ENGINE, "            if (edge.distance_A > lock.max_distance_A) continue;",
         "            if (j < i || edge.distance_A > lock.max_distance_A) continue;"),
    ]),
    ("symmetry audit ignores partial checkers (audit #2 M-02)", [
        (ENGINE, "                if (!img_pruned) {", "                if (false) {"),
    ]),
    ("stiffness oracle accepts non-bipartite bond graphs (audit #2 M-02)", [
        (STIFF, "    if (spec.require_bipartite) {  // 2-colour the bond graph", "    if (false) {  // 2-colour the bond graph"),
    ]),
    ("relative_stiffness without bounds checks (audit #2 S-02)", [
        (STIFF, "        if (local[k] >= n_species_) throw std::invalid_argument(\"Stiffness oracle: species index out of range.\");\n", ""),
    ]),
    ("x^1 falls through to POW_REAL (audit #3 M-01)", [
        (VM, """                if (n == 1) {
                    compile(base, out);
                    return;
                }
""", ""),
    ]),
    ("x^0 falls through to POW_REAL (audit #3 M-01)", [
        (VM, """                if (n == 0) {
                    compile(base, out);  // Still evaluated: an undefined base stays undefined
                    out.push_back({OpCode::POW_INT, 0, 0});
                    return;
                }
""", ""),
    ]),
    ("x^0 = 1 even for an undefined base (audit #3 M-01)", [
        (VM, "stack[sp - 1] = (std::isfinite(arg.lower()) && std::isfinite(arg.upper())) ? IvalFast(1.0, 1.0)",
         "stack[sp - 1] = true ? IvalFast(1.0, 1.0)"),
    ]),
    ("user identifiers may shadow literal symbols (audit #3 M-02)", [
        (VM, "            if (i - start >= 2 && in[start] == '_' && in[start + 1] == '_') {",
         "            if (false) {"),
    ]),
    ("symmetry breaking may be enabled twice (audit #3 M-03)", [
        (ENGINE, "    if (sym_breaker_) throw std::logic_error(", "    if (false) throw std::logic_error("),
    ]),
    ("relative_stiffness accepts over-long species vectors (audit #3 S-03)", [
        (STIFF, "if (species_per_site.size() != local_of_.size()) {", "if (species_per_site.size() < local_of_.size()) {"),
    ]),
    ("lattice passed to spglib untransposed (rows as columns; TODO 5e)", [
        (SYM, "            lattice_col[i][j] = topo_.lattice_matrix[j][i];", "            lattice_col[i][j] = topo_.lattice_matrix[i][j];"),
    ]),
    ("all sublattices one spglib atom type (TODO 5e)", [
        (SYM, "        types[a] = static_cast<int>(site.sublattice_id) + 1;", "        types[a] = 1;"),
    ]),
    ("Mode A trusts zero-coupling sites without the refill check (audit #4 M-01)", [
        (STIFF, "        if (cut_by_zero_sites) {", "        if (any_zero) {"),
    ]),
    ("Mode B clause drops the strain knob (audit #4 T-01)", [
        (STIFF, "        clause.push_back(-topo.site_vars[knob_site_][chosen[knob_site_]]);\n", ""),
    ]),
    ("Mode B clause omits the last non-maximal site (audit #4 T-01)", [
        (STIFF, "            if (!maximal_[local[k]]) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);",
         "            if (!maximal_[local[k]] && k + 1 != sites_.size()) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);"),
    ]),
    ("partial check treats undecided sites as fixed to the reference species (audit #4 T-01)", [
        (STIFF, "    std::vector<char> open(sites_.size(), 1);\n    bool any_fixed",
         "    std::vector<char> open(sites_.size(), 0);\n    bool any_fixed"),
    ]),
    ("partial clause omits the knob (audit #4 T-01)", [
        (STIFF, "    clause.push_back(-topo.site_vars[knob_site_][knob_species]);\n", ""),
    ]),
    ("solve() not claimed by the busy flag (audit #4 M-02)", [
        (ENGINE, '    const BusyScope busy(busy_, "solve");\n', ""),
    ]),
    ("oracle clauses assume species 0 dominates again (coupling range)", [
        (STIFF, "            if (!maximal_[local[k]]) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);",
         "            if (local[k] != dominant_) clause.push_back(-topo.site_vars[sites_[k]][local[k]]);"),
    ]),
    ("every species counted as maximal (coupling range)", [
        (STIFF, "                if (W[s][b] < W[k][b]) {", "                if (false) {"),
    ]),
    ("half-open bond in the stiffest completion keeps the fixed end's own coupling (coupling range)", [
        (STIFF, "oi ? row_max_[sp[e.j]] :", "oi ? w_[sp[e.j] * n_species_ + sp[e.j]] :"),
    ]),
    ("pair-lock clauses dropped", [
        (ENGINE, "            if (edge.distance_A > lock.max_distance_A) continue;", "            if (true) continue;"),
    ]),
    ("charge target never asserted", [
        (ENGINE, """        solver_.add(it->second);
        solver_.add(0);""", "        (void)it;"),
    ]),
]


def mutate_text(text: str, old: str, new) -> str:
    count = text.count(old)
    if count != 1:
        raise RuntimeError(f"pattern occurs {count}x: {old[:60]!r}")
    if new is None:
        start = text.index(old)
        end = text.index("            case OpCode::", start + len(old))
        return text[:start] + OLD_LOG + text[end:]
    return text.replace(old, new)


def mem_available_gb() -> float:
    try:
        for line in pathlib.Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024 / 1024
    except OSError:
        pass
    return 8.0


TEST_MEMORY_BYTES = 4 * 1024 ** 3
PRLIMIT = shutil.which("prlimit")


def run(cmd, timeout, cwd, cap_memory=False, env=None):
    # A runaway mutant should fail on its own, not take the machine down with it. The cap is set
    # by util-linux prlimit rather than preexec_fn, which Python documents as unsafe in
    # multi-threaded programs (the worker pool runs this from several threads)
    if cap_memory and PRLIMIT:
        cmd = [PRLIMIT, f"--as={TEST_MEMORY_BYTES}", "--", *cmd]
    try:
        return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return None


FILES = [ENGINE, VM, SYM, TYPES, STIFF]
TEST_TARGETS = ["test_interval_vm", "test_guards", "test_equivalence", "test_large_cells",
                "test_random_differential", "_mat_sat_cas"]
VENV_PYTHON = pathlib.Path.home() / ".venv/bin/python"
# Copied into each worker tree (the rest of the repository is not needed to build and test)
TREE = ["CMakeLists.txt", "include", "src", "python", "tests"]


def tests_for(seeds: int):
    return (["test_interval_vm"], ["test_guards"], ["test_equivalence"],
            ["test_large_cells", "burnside", "3", "2"],
            ["test_large_cells", "reverify", "4", "300"],
            ["test_large_cells", "r3c"],
            ["test_large_cells", "vacancy"],
            ["test_random_differential", str(seeds), "1"],
            ["python", "tests/test_stiffness_oracle.py"])


def sync_tree(src_root: pathlib.Path, dst_root: pathlib.Path):
    """Mirror TREE into dst, copying only files whose content differs (keeps incremental builds)."""
    for entry in TREE:
        src = src_root / entry
        paths = [src] if src.is_file() else [p for p in src.rglob("*") if p.is_file() and "__pycache__" not in p.parts]
        for f in paths:
            rel = f.relative_to(src_root)
            out = dst_root / rel
            data = f.read_bytes()
            if not out.exists() or out.read_bytes() != data:
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(data)


class Worker:
    """An isolated copy of the project with its own build directory. Mutants are applied here,
    never to the real source tree, so a crash or kill cannot leave the user's sources mutated."""

    def __init__(self, idx: int, main_build: pathlib.Path, jobs: int):
        self.root = main_build / "mutation_workers" / f"w{idx}"
        self.build = self.root / "build"
        self.jobs = jobs
        self.main_build = main_build
        self.pristine = {}

    def prepare(self):
        sync_tree(ROOT, self.root)
        self.pristine = {f: (self.root / f).read_text() for f in FILES}
        cache = (self.main_build / "CMakeCache.txt").read_text()
        def cached(key):
            m = re.search(rf"^{key}:[A-Z]+=(.*)$", cache, re.M)
            return m.group(1) if m else ""
        if not (self.build / "CMakeCache.txt").exists():
            cfg = ["cmake", "-S", str(self.root), "-B", str(self.build), "-DCMAKE_BUILD_TYPE=Release",
                   f"-DCMAKE_PREFIX_PATH={cached('CMAKE_PREFIX_PATH')}",
                   f"-DMAT_SAT_CAS_CADICAL_ROOT={self.main_build / 'external' / 'cadical'}",
                   f"-DFETCHCONTENT_SOURCE_DIR_NANOBIND={self.main_build / '_deps' / 'nanobind-src'}"]
            if VENV_PYTHON.exists():
                cfg += ["-DMAT_SAT_CAS_BUILD_PYTHON=ON", f"-DPython_EXECUTABLE={VENV_PYTHON}"]
            r = run(cfg, 900, ROOT)
            if r is None or r.returncode != 0:
                raise RuntimeError(f"configuring {self.root} failed:\n{(r.stdout + r.stderr)[-2000:] if r else 'timeout'}")
        return self.build_targets()

    def restore(self):
        for f, text in self.pristine.items():
            path = self.root / f
            if path.read_text() != text:
                path.write_text(text)  # New mtime, so the build recompiles it

    def build_targets(self) -> bool:
        r = run(["cmake", "--build", str(self.build), "-j", str(self.jobs), "--target", *TEST_TARGETS], 1800, self.root)
        return r is not None and r.returncode == 0

    def run_tests(self, seeds: int):
        """None if every test passes, else a description of the first failure."""
        env = dict(os.environ, PYTHONPATH=str(self.build / "python"))
        for test in tests_for(seeds):
            if test[0] == "python":
                if not VENV_PYTHON.exists():
                    continue
                r = run([str(VENV_PYTHON), *test[1:]], 180, self.root, cap_memory=True, env=env)
            else:
                # Healthy runs take <= ~30 s; a hang (e.g. an unusable oracle clause making
                # CaDiCaL loop) counts as a failure
                r = run([str(self.build / test[0]), *test[1:]], 180, self.root, cap_memory=True)
            if r is None:
                return f"{test[0]} (timeout)"
            if r.returncode != 0:
                why = next((l.strip() for l in (r.stderr + r.stdout).splitlines() if "CHECK FAILED" in l or "FAIL" in l),
                           "nonzero exit")
                return f"{test[0]}: {why}"
        return None

    def check(self, name, edits, seeds):
        self.restore()
        try:
            for f, old, new in edits:
                path = self.root / f
                path.write_text(mutate_text(path.read_text(), old, new))
        except RuntimeError as e:
            return "STALE", str(e)
        if not self.build_targets():
            return "BUILD?", "mutant does not compile"
        failure = self.run_tests(seeds)
        return ("KILLED", f"by {failure}") if failure else ("SURVIV", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", default="build/rel", help="main build dir (provides CaDiCaL, nanobind, cache)")
    ap.add_argument("--seeds", type=int, default=200)
    ap.add_argument("--only", default="", help="run only mutants whose name contains this")
    ap.add_argument("--start-at", default="", help="skip mutants before the first whose name contains this")
    ap.add_argument("--workers", type=int, default=0, help="parallel workers (default: by memory and cores)")
    ap.add_argument("--jobs", type=int, default=0, help="compile jobs per worker (default: by free memory)")
    args = ap.parse_args()
    main_build = (ROOT / args.build).resolve()

    selected, started = [], not args.start_at
    for name, edits in MUTATIONS:
        if args.only and args.only not in name:
            continue
        if not started:
            started = args.start_at in name
            if not started:
                continue
        selected.append((name, edits))
    if not selected:
        print("No mutants selected.")
        return

    # SymEngine/nanobind translation units need ~1.5 GB each and tests stay well under their 4 GB
    # cap, so budget ~2 GB of free memory per concurrent compile job
    budget = max(1, int(mem_available_gb() // 2))
    workers = args.workers or max(1, min(4, (os.cpu_count() or 2) // 4, budget, len(selected)))
    jobs = args.jobs or max(1, budget // workers)
    print(f"{len(selected)} mutants, {workers} workers x {jobs} compile jobs", flush=True)

    pool = [Worker(k, main_build, jobs) for k in range(workers)]
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:
        ok = list(ex.map(lambda w: w.prepare(), pool))
    if not all(ok):
        sys.exit("A worker tree failed to build from the unmutated sources; fix the build first.")
    baseline = pool[0].run_tests(args.seeds)
    if baseline:
        sys.exit(f"The unmutated code already fails a test ({baseline}); mutation results would be meaningless.")
    print("Baseline: unmutated code passes every test", flush=True)

    todo = queue.Queue()
    for item in selected:
        todo.put(item)
    results, lock = {}, threading.Lock()

    def drain(w: Worker):
        while True:
            try:
                name, edits = todo.get_nowait()
            except queue.Empty:
                w.restore()
                return
            verdict, detail = w.check(name, edits, args.seeds)
            with lock:
                results[name] = (verdict, detail)
                print(f"[{verdict}] {name}" + (f"\n           {detail}" if detail else ""), flush=True)

    t0 = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:
        list(ex.map(drain, pool))

    bad = [n for n, _ in selected if results[n][0] != "KILLED"]
    print(f"\n{len(selected)} mutants in {time.monotonic() - t0:.0f} s: "
          + (f"{len(bad)} surviving / stale / not compiling: {bad}" if bad else "all killed."))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
