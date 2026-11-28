# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2026 Troy Jacobs
"""High-level Python & pymatgen interface for mat-sat-cas."""
from __future__ import annotations

import re
from typing import Dict, List, Sequence
from ._mat_sat_cas import (
    CrystalTopology,
    EngineStats,
    InorganicSatCasEngine,
    NeighborEdge,
    SolvedCrystal,
    SpeciesDef,
    SublatticeDef,
    WyckoffSite,
    sanitize_chem_token,
)


def frac(sublattice: str, ion_symbol: str) -> str:
    """Helper returning SymEngine-safe species fraction identifier, e.g. frac('B', 'Zr4+')."""
    return f"frac_{sublattice}_{sanitize_chem_token(ion_symbol)}"


def topology_from_pymatgen(
    structure,  # pymatgen.core.Structure
    sublattice_species: Dict[str, Sequence[SpeciesDef]],
    site_sublattice_labels: Sequence[str],
    neighbor_cutoff_A: float = 4.2,
    extra_virtual_sublattices: Dict[str, Sequence[SpeciesDef]] | None = None,
) -> CrystalTopology:
    """
    Converts any pymatgen.core.Structure (or loaded .cif) into a C++20 CrystalTopology,
    populating 3D periodic neighbor shells and optional non-spatial structural knobs
    (such as hopper-crystal terrace angles).
    """
    if len(site_sublattice_labels) != len(structure.sites):
        raise ValueError(f"site_sublattice_labels has {len(site_sublattice_labels)} entries but the "
                         f"structure has {len(structure.sites)} sites")
    if not (neighbor_cutoff_A > 0 and neighbor_cutoff_A < float("inf")):
        raise ValueError(f"neighbor_cutoff_A must be a positive finite distance, got {neighbor_cutoff_A}")
    unknown = set(site_sublattice_labels) - set(sublattice_species)
    if unknown:
        raise ValueError(f"site_sublattice_labels uses undefined sublattices: {sorted(unknown)}")

    topo = CrystalTopology()
    topo.lattice_matrix = [list(row) for row in structure.lattice.matrix]

    sub_names = list(sublattice_species.keys())
    sub_id_map = {name: idx for idx, name in enumerate(sub_names)}
    sub_site_lists: Dict[str, List[int]] = {name: [] for name in sub_names}

    sites: List[WyckoffSite] = []
    all_nbrs = structure.get_all_neighbors(neighbor_cutoff_A)

    for idx, (pmg_site, sub_label) in enumerate(zip(structure.sites, site_sublattice_labels, strict=True)):
        sid = sub_id_map[sub_label]
        sub_site_lists[sub_label].append(idx)
        # Periodic images of the site itself (index == idx) are kept: on a short supercell axis
        # they are real bonds, and pair locks turn "s next to s" into a ban on s at that site
        edges = [NeighborEdge(int(nbr.index), float(nbr.nn_distance)) for nbr in all_nbrs[idx]]
        # Wrap into [0, 1); (-1e-17) % 1.0 is 1.0 in floating point, so snap that back to 0
        fc = [0.0 if (w := float(x) % 1.0) >= 1.0 else w for x in pmg_site.frac_coords]
        sites.append(WyckoffSite(sid, fc, edges))

    sub_defs = [
        SublatticeDef(name, list(sublattice_species[name]), sub_site_lists[name])
        for name in sub_names
    ]

    # Optional global discrete design knobs (e.g., hopper terrace geometry site fixed at origin)
    if extra_virtual_sublattices:
        for vname, vspecies in extra_virtual_sublattices.items():
            vid = len(sub_defs)
            vsite_idx = len(sites)
            # is_spatial=False keeps the knob out of spglib; a real atom at [0,0,0] would
            # break every supercell translation
            sites.append(WyckoffSite(vid, [0.0, 0.0, 0.0], []))
            sub_defs.append(SublatticeDef(vname, list(vspecies), [vsite_idx], is_spatial=False))

    topo.sites = sites
    topo.sublattices = sub_defs
    return topo


def _pymatgen_species(symbol: str, species_map):
    """'Fe3+' -> Species('Fe', 3); 'Fe' -> Element; species_map overrides (None = omit the site)."""
    from pymatgen.core import Element, Species

    if species_map and symbol in species_map:
        mapped = species_map[symbol]
        if mapped is None:
            return None
        symbol = mapped
    match = re.fullmatch(r"([A-Z][a-z]?)(\d*)([+-])", symbol)
    try:
        if match:  # 'Qq3+' matches the pattern but is no element: same error as below
            element, magnitude, sign = match.groups()
            return Species(element, (int(magnitude) if magnitude else 1) * (1 if sign == "+" else -1))
        return Element(symbol)
    except ValueError:
        raise ValueError(
            f"Species symbol {symbol!r} is not an element or ion; pass species_map={{{symbol!r}: 'Fe3+'}} "
            f"to rename it, or {{{symbol!r}: None}} to leave the site empty (e.g. a vacancy)"
        ) from None


def solution_to_pymatgen(solution: SolvedCrystal, topology: CrystalTopology, *, fixed_sites=None,
                         species_map=None):
    """
    Converts a solved crystal into a pymatgen Structure (e.g. for CIF export, VESTA or Jupyter).

    * Sites of spatial sublattices become atoms of their chosen species. Ion symbols like 'Fe3+'
      become oxidation-state-decorated Species (CIF writers record the oxidation numbers); plain
      element symbols become Elements.
    * Non-spatial sublattices (design knobs such as a strain state) are not atoms: their choices
      go into structure.properties["mat_sat_cas_knobs"] as {sublattice name: species symbol}.
    * fixed_sites: an optional pymatgen Structure with the atoms that were not part of the search
      (e.g. the A-site and oxygen sublattices of a perovskite). It must use the same lattice.
    * species_map: {symbol: replacement symbol or None}, for symbols that are not chemical
      (None omits the site, e.g. for vacancies).
    """
    from pymatgen.core import Lattice, Structure

    lattice = Lattice(topology.lattice_matrix)
    species, coords, knobs = [], [], {}
    sublattices = topology.sublattices
    for site, symbol in zip(topology.sites, solution.symbols_per_site, strict=True):
        sub = sublattices[site.sublattice_id]
        if not sub.is_spatial:
            knobs[sub.name] = symbol
            continue
        sp = _pymatgen_species(symbol, species_map)
        if sp is not None:
            species.append(sp)
            coords.append(list(site.frac_coords))
    if fixed_sites is not None:
        if not fixed_sites.lattice.matrix.shape == (3, 3) or not all(
            abs(a - b) < 1e-6 for row_a, row_b in zip(fixed_sites.lattice.matrix, lattice.matrix)
            for a, b in zip(row_a, row_b)
        ):
            raise ValueError("fixed_sites must use the same lattice as the topology")
        for site in fixed_sites:
            species.append(site.species)
            coords.append(list(site.frac_coords))
    structure = Structure(lattice, species, coords)
    structure.properties["mat_sat_cas_knobs"] = knobs
    structure.properties["mat_sat_cas_gate_values"] = dict(solution.gate_values)
    return structure


def _cif_comment_field(text) -> str:
    # A line break would end the '#' comment and let the rest be read as CIF data
    text = str(text)
    if any(ch in text for ch in "\r\n\x00"):
        raise ValueError(f"Name {text!r} contains a line break or NUL and cannot be written into a CIF comment")
    return text


def solution_to_cif(solution: SolvedCrystal, topology: CrystalTopology, path=None, *, fixed_sites=None,
                    species_map=None, symprec=None) -> str:
    """
    CIF text for a solved crystal (see solution_to_pymatgen for the arguments). Knob choices and
    gate values are recorded as '#' comment lines, since CIF has no field for them. symprec: pass
    e.g. 0.01 to write the structure in its detected space group instead of P1. Writes the file
    if `path` is given and returns the text either way.
    """
    from pymatgen.io.cif import CifWriter

    structure = solution_to_pymatgen(solution, topology, fixed_sites=fixed_sites, species_map=species_map)
    header = ["# Generated by mat-sat-cas"]
    for name, choice in structure.properties["mat_sat_cas_knobs"].items():
        header.append(f"# knob {_cif_comment_field(name)} = {_cif_comment_field(choice)}")
    for name, value in sorted(structure.properties["mat_sat_cas_gate_values"].items()):
        header.append(f"# gate {_cif_comment_field(name)} = {value:.6g}")
    text = "\n".join(header) + "\n" + str(CifWriter(structure, symprec=symprec))
    if path is not None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
    return text


__all__ = [
    "CrystalTopology",
    "EngineStats",
    "InorganicSatCasEngine",
    "SolvedCrystal",
    "SpeciesDef",
    "frac",
    "solution_to_cif",
    "solution_to_pymatgen",
    "sanitize_chem_token",
    "topology_from_pymatgen",
]