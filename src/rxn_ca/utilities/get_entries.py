from rxn_network.entries.corrections import CarbonateCorrection
from rxn_network.entries.entry_set import GibbsEntrySet
from rxn_network.entries.utils import process_entries
from mp_api.client import MPRester
from pymatgen.core import Composition
from pymatgen.entries.computed_entries import ComputedStructureEntry


from typing import List


def _without_carbonate_correction(entry):
    adj = [a for a in entry.energy_adjustments if not isinstance(a, CarbonateCorrection)]
    if len(adj) == len(entry.energy_adjustments):
        return entry
    d = entry.as_dict()
    d["energy_adjustments"] = [a.as_dict() for a in adj]
    return type(entry).from_dict(d)

def get_entries(chem_sys: str,
                metastability_cutoff: float = 0.1,
                ensure_phases: List[str] = [],
                custom_entries: List = [],
                thermo_types: List[str] = ["GGA_GGA+U"],
                filter_at_temperature: int = 300,
                exclude_theoretical_phases: bool = False,
                exclude_phases: List[str] = [],
                apply_carbonate_correction: bool = True,
                **kwargs) -> GibbsEntrySet:
    # Note: custom entries should be retrieved from MP using the
    # additional_criteria={"thermo_types": ["GGA_GGA+U"]} option
    # process_entries builds each Gibbs entry from the entry's structure, so a
    # plain ComputedEntry would fail there, after the download
    for e in custom_entries:
        if not isinstance(e, ComputedStructureEntry):
            raise TypeError(f"custom_entries must be ComputedStructureEntry objects, got {type(e).__name__}")
    # First we enumerate entries
    with MPRester() as mpr:
        mp_computed_struct_entries = mpr.get_entries_in_chemsys(
            elements=chem_sys,
            additional_criteria={"thermo_types": thermo_types},
        )
        theoretical = set()
        ids = sorted({str(e.data["material_id"]) for e in mp_computed_struct_entries if "material_id" in e.data})
        if exclude_theoretical_phases and ids:  # an empty material_ids is no filter: every theoretical material
            theoretical = {str(d.material_id) for d in mpr.materials.summary.search(
                material_ids=ids, theoretical=True, fields=["material_id"])}

    # exclude_phases are dropped (every entry of the formula) before the hull is
    # built, as if Materials Project had none: a phase that DFT places too low
    # no longer pushes other phases past the metastability cutoff. An excluded
    # phase wins over ensure_phases.
    drop = {Composition(f).reduced_formula for f in exclude_phases}
    ensure_phases = [f for f in ensure_phases if Composition(f).reduced_formula not in drop]
    all_entries = [e for e in [*custom_entries, *mp_computed_struct_entries]
                   if e.composition.reduced_formula not in drop]
    # exclude_theoretical_phases drops every entry MP marks theoretical, per material and before
    # the hull, so a theoretical polymorph can neither win the polymorph selection nor shift the
    # hull. An ensure_phases formula with no observed entry keeps its theoretical ones (e.g.
    # Ca3Co4O9, real but theoretical in MP).
    is_theo = lambda e: str(e.data.get("material_id")) in theoretical
    keep = {Composition(f).reduced_formula for f in ensure_phases} - {
        e.composition.reduced_formula for e in all_entries if not is_theo(e)}
    all_entries = [e for e in all_entries if not is_theo(e) or e.composition.reduced_formula in keep]
    entry_set = process_entries(
        all_entries,
        300, 
        e_above_hull=1.0,
        formulas_to_include=ensure_phases,
        calculate_e_above_hulls=True,
        filter_at_temperature=filter_at_temperature,
        **kwargs
    )

    if not apply_carbonate_correction:
        # process_entries always applies rxn-network's carbonate correction; strip it
        entry_set = GibbsEntrySet([_without_carbonate_correction(e) for e in entry_set],
                                  calculate_e_above_hulls=True)

    stable_entries = entry_set.filter_by_stability(metastability_cutoff,
                                                   include_polymorphs=kwargs.get("include_polymorphs", False))

    return stable_entries
