// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Troy Jacobs

#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/unordered_map.h>
#include <nanobind/stl/vector.h>

#include "mat_sat_cas/engine.hpp"
#include "mat_sat_cas/stiffness_oracle.hpp"

#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/tuple.h>

namespace nb = nanobind;
using namespace mat_sat_cas;

namespace {

// Python view of the engine. Python oracles typically reach the engine again (e.g. through module
// globals), and a cycle through a C++ object is invisible to Python's garbage collector unless
// the type reports its references: so the engine owns every retained Python callable here and
// exposes them via tp_traverse / tp_clear.
struct PyEngine : InorganicSatCasEngine {
    using InorganicSatCasEngine::InorganicSatCasEngine;
    std::vector<nb::object> py_refs;

    // Python never gets the engine's own topology: its fields are writable, and gates and the
    // symmetry breaker index into it. Oracles share one copy (the topology never changes after
    // construction, so the copy stays exact; an oracle that edits it only confuses itself)
    nb::handle topology_copy() {
        if (!topo_copy_.is_valid()) {
            topo_copy_ = nb::cast(topology(), nb::rv_policy::copy);
            py_refs.push_back(topo_copy_);  // Owned like the callables (tp_traverse / tp_clear)
        }
        return topo_copy_;
    }

private:
    nb::object topo_copy_;
};

// The helpers below take a topology from Python: it must belong to an engine (variables assigned)
// and match the assignment's length
void check_assignment_shape(const CrystalTopology& topo, std::size_t n) {
    if (topo.site_vars.size() != topo.sites.size() || n != topo.sites.size()) {
        throw std::invalid_argument("Expected an engine's topology (engine.topology) and one entry per site (" +
                                    std::to_string(topo.sites.size()) + "), got " + std::to_string(n) + ".");
    }
}

int engine_tp_traverse(PyObject* self, visitproc visit, void* arg) {
    Py_VISIT(Py_TYPE(self));
    if (!nb::inst_ready(self)) return 0;
    for (const nb::object& o : nb::inst_ptr<PyEngine>(self)->py_refs) Py_VISIT(o.ptr());
    return 0;
}

int engine_tp_clear(PyObject* self) {
    if (!nb::inst_ready(self)) return 0;
    PyEngine* eng = nb::inst_ptr<PyEngine>(self);
    // Drop the C++ closures first: they hold borrowed handles to the objects released below, and
    // a finalizer in the collected cycle could otherwise still call solve() through them
    eng->clear_oracles();
    eng->py_refs.clear();
    return 0;
}

PyType_Slot kEngineSlots[] = {
    {Py_tp_traverse, reinterpret_cast<void*>(engine_tp_traverse)},
    {Py_tp_clear, reinterpret_cast<void*>(engine_tp_clear)},
    {0, nullptr},
};

} // namespace

NB_MODULE(_mat_sat_cas, m) {
    m.doc() = "mat-sat-cas: C++20 IPASIR-UP + SymEngine Interval + Spglib Crystal Inverse-Design Engine";

    m.def("sanitize_chem_token", &sanitize_chem_token, nb::arg("raw"),
          "Converts ionic labels like 'Zr4+' into SymEngine-safe identifiers ('Zr4_p').");

    nb::class_<SpeciesDef>(m, "SpeciesDef")
        .def(nb::init<std::string, int, std::unordered_map<std::string, double>>(),
             nb::arg("symbol"), nb::arg("formal_charge") = 0,
             nb::arg("props") = std::unordered_map<std::string, double>{})
        .def_rw("symbol", &SpeciesDef::symbol)
        .def_rw("formal_charge", &SpeciesDef::formal_charge)
        .def_rw("props", &SpeciesDef::props);

    nb::class_<NeighborEdge>(m, "NeighborEdge")
        .def(nb::init<std::size_t, double>(), nb::arg("target_site"), nb::arg("distance_A"))
        .def_rw("target_site", &NeighborEdge::target_site)
        .def_rw("distance_A", &NeighborEdge::distance_A);

    nb::class_<WyckoffSite>(m, "WyckoffSite")
        .def(nb::init<std::size_t, std::array<double, 3>, std::vector<NeighborEdge>>(),
             nb::arg("sublattice_id"), nb::arg("frac_coords"),
             nb::arg("neighbors") = std::vector<NeighborEdge>{})
        .def_rw("sublattice_id", &WyckoffSite::sublattice_id)
        .def_rw("frac_coords", &WyckoffSite::frac_coords)
        .def_rw("neighbors", &WyckoffSite::neighbors);

    nb::class_<SublatticeDef>(m, "SublatticeDef")
        .def(nb::init<std::string, std::vector<SpeciesDef>, std::vector<std::size_t>, bool>(),
             nb::arg("name"), nb::arg("species"), nb::arg("site_indices"),
             nb::arg("is_spatial") = true)
        .def_rw("name", &SublatticeDef::name)
        .def_rw("species", &SublatticeDef::species)
        .def_rw("site_indices", &SublatticeDef::site_indices)
        .def_rw("is_spatial", &SublatticeDef::is_spatial);

    nb::class_<CrystalTopology>(m, "CrystalTopology")
        .def(nb::init<>())
        .def_rw("lattice_matrix", &CrystalTopology::lattice_matrix)
        .def_rw("sublattices", &CrystalTopology::sublattices)
        .def_rw("sites", &CrystalTopology::sites)
        .def("site_var", [](const CrystalTopology& t, std::size_t site, std::size_t sp) {
            return t.site_vars.at(site).at(sp);
        });

    nb::class_<SolvedCrystal>(m, "SolvedCrystal")
        .def_ro("species_per_site", &SolvedCrystal::species_per_site)
        .def_ro("symbols_per_site", &SolvedCrystal::symbols_per_site)
        .def_ro("gate_values", &SolvedCrystal::gate_values);

    nb::class_<EngineStats>(m, "EngineStats")
        .def_ro("interval_conflicts", &EngineStats::interval_conflicts)
        .def_ro("symmetry_conflicts", &EngineStats::symmetry_conflicts)
        .def_ro("theory_propagations", &EngineStats::theory_propagations)
        .def_ro("lazy_reasons_materialized", &EngineStats::lazy_reasons_materialized)
        .def_ro("guided_decisions", &EngineStats::guided_decisions)
        .def_ro("full_oracle_calls", &EngineStats::full_oracle_calls)
        .def_ro("leaf_gate_rejections", &EngineStats::leaf_gate_rejections)
        .def_ro("leaf_symmetry_rejections", &EngineStats::leaf_symmetry_rejections)
        .def_ro("symmetry_propagations", &EngineStats::symmetry_propagations)
        .def_ro("oracle_symmetry_audits", &EngineStats::oracle_symmetry_audits)
        .def_ro("partial_checker_calls", &EngineStats::partial_checker_calls)
        .def_ro("partial_checker_conflicts", &EngineStats::partial_checker_conflicts);

    nb::class_<HelicityStiffnessOracle>(m, "HelicityStiffnessOracle",
        "Native phase-stiffness oracle (see stiffness_oracle.hpp); returned by "
        "InorganicSatCasEngine.add_helicity_stiffness_oracle")
        .def("relative_stiffness", [](const HelicityStiffnessOracle& o, const std::vector<std::size_t>& species) {
            const auto r = o.relative_stiffness(species);
            return std::vector<double>(r.begin(), r.end());
        }, nb::arg("species_per_site"), "rho/rho_reference along a, b, c for a full assignment")
        .def("conflict_clause", [](const HelicityStiffnessOracle& o, const std::vector<std::size_t>& species,
                                   const CrystalTopology& topo) {
            check_assignment_shape(topo, species.size());
            for (std::size_t s = 0; s < species.size(); ++s)
                if (species[s] >= topo.site_vars[s].size()) throw std::invalid_argument("species index out of range");
            return o(species, topo);
        }, nb::arg("species_per_site"), nb::arg("topology"),
           "The clause the oracle returns for a full assignment (empty = accepted); for testing")
        .def("partial_clause", [](const HelicityStiffnessOracle& o, const std::vector<SpeciesMask>& domains,
                                  const CrystalTopology& topo) {
            check_assignment_shape(topo, domains.size());
            for (std::size_t s = 0; s < domains.size(); ++s)
                if (domains[s] == 0 || (domains[s] & ~full_mask(topo.site_vars[s].size())) != 0)
                    throw std::invalid_argument("domain masks must be non-empty and within the site's species");
            return o.check_partial(domains, topo);
        }, nb::arg("domains"), nb::arg("topology"),
           "The partial-assignment checker's clause for bit-mask domains (empty = no pruning); for testing")
        .def_prop_ro("counts", [](const HelicityStiffnessOracle& o) {
            nb::dict d;
            d["percolation_cut"] = o.counts().percolation_cut;
            d["too_soft"] = o.counts().too_soft;
            d["accepted"] = o.counts().accepted;
            d["partial_pruned"] = o.counts().partial_pruned;
            return d;
        }, "Verdict counts: percolation_cut (Mode A), too_soft (Mode B), accepted");

    nb::class_<PyEngine>(m, "InorganicSatCasEngine", nb::type_slots(kEngineSlots))
        .def(nb::init<CrystalTopology>(), nb::arg("topology"))
        .def("add_charge_neutrality", &InorganicSatCasEngine::add_charge_neutrality,
             nb::arg("target_net_charge") = 0)
        .def("add_symbolic_interval_gate", &InorganicSatCasEngine::add_symbolic_interval_gate,
             nb::arg("name"), nb::arg("expr_leq_zero"))
        .def("enable_space_group_symmetry_breaking",
             &InorganicSatCasEngine::enable_space_group_symmetry_breaking,
             nb::arg("symprec") = 1e-3)
        .def("add_local_pair_lock", [](PyEngine& eng,
                                       const std::string& name,
                                       double max_distance_A,
                                       nb::callable py_rule) {
            // The rule is only called while compiling the lock (here), so it is not retained
            LocalPairLock lock{
                name, max_distance_A,
                [&py_rule](const SpeciesDef& a, const SpeciesDef& b, double dist) -> bool {
                    nb::gil_scoped_acquire gil;
                    return nb::cast<bool>(py_rule(a, b, dist));
                }
            };
            eng.add_local_pair_lock(lock);
        }, nb::arg("name"), nb::arg("max_distance_A"), nb::arg("rule"))
        .def("enable_oracle_symmetry_audit", &InorganicSatCasEngine::enable_oracle_symmetry_audit,
             nb::arg("perms_per_call") = 8,
             "Re-run oracles on symmetry images of each candidate; solve() raises RuntimeError if a "
             "verdict differs (the oracle is not symmetry-invariant).")
        .def("add_full_model_oracle", [](PyEngine& eng, nb::callable py_oracle) {
            // The engine owns the callable via py_refs (visible to the GC); the C++ closure only
            // borrows it
            nb::handle py_topo = eng.topology_copy();
            eng.add_full_model_oracle(  // Throws if the engine is busy: register the callable after
                [fn = nb::handle(py_oracle), py_topo](std::span<const std::size_t> chosen, const CrystalTopology&) {
                    nb::gil_scoped_acquire gil;
                    std::vector<std::size_t> vec(chosen.begin(), chosen.end());
                    return nb::cast<std::vector<int>>(fn(vec, py_topo));
                });
            eng.py_refs.push_back(py_oracle);
        }, nb::arg("oracle"))
        .def("set_time_limit", &InorganicSatCasEngine::set_time_limit, nb::arg("seconds"),
             "Wall-clock budget per solve() call (<= 0 disables)")
        .def("set_conflict_limit", &InorganicSatCasEngine::set_conflict_limit, nb::arg("conflicts"),
             "Conflict budget per internal search, i.e. per returned crystal (<= 0 disables)")
        .def_prop_ro("last_solve_budget_exhausted", &InorganicSatCasEngine::last_solve_budget_exhausted,
                     "True if the last solve() stopped early because a budget ran out")
        .def("add_helicity_stiffness_oracle",
            [](PyEngine& eng, const std::string& sublattice, const std::vector<std::vector<double>>& pair_weight,
               const std::vector<std::tuple<std::size_t, std::size_t, double, double, double>>& bonds,
               const std::string& knob_sublattice, const std::string& requirement_property,
               std::size_t dominant_species, double zero_tol, bool prune_partial, bool require_bipartite) {
                StiffnessOracleSpec spec;
                spec.sublattice = sublattice;
                spec.pair_weight = pair_weight;
                for (const auto& [i, j, dx, dy, dz] : bonds) spec.bonds.push_back({i, j, {dx, dy, dz}});
                spec.knob_sublattice = knob_sublattice;
                spec.requirement_property = requirement_property;
                spec.dominant_species = dominant_species;
                spec.zero_tol = zero_tol;
                spec.require_bipartite = require_bipartite;
                auto oracle = std::make_shared<HelicityStiffnessOracle>(eng.topology(), std::move(spec));
                eng.add_full_model_oracle([oracle](std::span<const std::size_t> chosen, const CrystalTopology& topo) {
                    return (*oracle)(chosen, topo);
                });
                if (prune_partial) {
                    eng.add_partial_assignment_checker(
                        [oracle](std::span<const SpeciesMask> domains, const CrystalTopology& topo) {
                            return oracle->check_partial(domains, topo);
                        });
                }
                return oracle;
            },
            nb::arg("sublattice"), nb::arg("pair_weight"), nb::arg("bonds"), nb::arg("knob_sublattice"),
            nb::arg("requirement_property"), nb::arg("dominant_species") = 0, nb::arg("zero_tol") = 1e-9,
            nb::arg("prune_partial") = true, nb::arg("require_bipartite") = true,
            "Add the native helicity-stiffness oracle; bonds are (i, j, da, db, dc) with fractional "
            "deltas. Runs in C++ without the GIL. Returns the oracle (for counts / cross-checks).")
        .def("solve", [](PyEngine& eng, std::size_t max_solutions) {
            nb::gil_scoped_release release; // Run C++20 CDCL + Interval + Spglib loop GIL-free!
            return eng.solve(max_solutions);
        }, nb::arg("max_solutions") = 5)
        .def_prop_ro("stats", &InorganicSatCasEngine::stats)
        .def_prop_ro("spacegroup_symbol", [](const PyEngine& eng) -> std::string {
            return eng.symmetry_info() ? eng.symmetry_info()->international_symbol() : "disabled";
        })
        .def_prop_ro("num_symmetries", [](const PyEngine& eng) -> std::size_t {
            return eng.symmetry_info() ? eng.symmetry_info()->num_symmetries() : 0;
        })
        .def_prop_ro("symmetry_permutations",
            [](const PyEngine& eng) -> std::vector<std::vector<std::size_t>> {
                return eng.symmetry_info() ? eng.symmetry_info()->permutations()
                                           : std::vector<std::vector<std::size_t>>{};
            }, "Non-identity site permutations used for lex-leader symmetry breaking")
        .def_prop_ro("topology", [](const PyEngine& eng) { return eng.topology(); },
                     "A copy of the engine's topology (with DIMACS variables assigned), for site_var(); "
                     "editing it does not affect the engine");
}