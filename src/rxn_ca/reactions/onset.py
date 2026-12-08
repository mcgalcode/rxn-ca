"""3-Parameter Onset model for the Precursor Genome (Walters et al. arXiv:2611.23527 (2026))."""
from __future__ import annotations

import json
import math
from functools import cache
from importlib.resources import files

from rxn_network.entries.entry_set import GibbsEntrySet
from rxn_network.reactions.computed import ComputedReaction

from ..phases.solid_phase_set import SolidPhaseSet, process_composition

PGO_B0 = 5.884
PGO_B1 = 3.66e-4     # 1/K
PGO_B2 = 0.203
PGO_B3 = 1.21        # 1/(eV/atom)
PGO_SIGMA = 0.305
TAMMANN_FRACTION = 2 / 3
PGO_DWELL_RANGE_C = (200, 1100)
REFERENCE_TABLE = "onset_reference_temperatures.json"
_C_TO_K = 273.15


def pgo_dwell_temperature(t_ref_min: float) -> float:
    t_c = 100 * math.floor((TAMMANN_FRACTION * t_ref_min - _C_TO_K) / 100)
    return min(max(t_c, PGO_DWELL_RANGE_C[0]), PGO_DWELL_RANGE_C[1]) + _C_TO_K


def pgo_onset_temperature(melting_points, energy_per_atom: float) -> float:
    t_min, t_max = min(melting_points), max(melting_points)
    if t_min <= 0:
        raise ValueError(f"onset model needs positive reference temperatures, got {t_min} K")
    return math.exp(PGO_B0 + PGO_B1 * t_min + PGO_B2 * t_max / t_min + PGO_B3 * energy_per_atom)


def reaction_energy_at(rxn: ComputedReaction, temp: float, entries: GibbsEntrySet = None,
                       moved: dict = None) -> float:
    if entries is not None:
        # energies by formula from a fixed entry set: rxn's own entries (and any shift on them) are not used
        # (the lowest polymorph at temp, as the onset model was fit). moved, if given, keeps entries moved to each
        # temp, so a scorer moves them once per dwell T and not once per reaction.
        if moved is None:
            at_temp = entries.get_entries_with_new_temperature(temp)
        else:
            if temp not in moved:
                moved[temp] = entries.get_entries_with_new_temperature(temp)
            at_temp = moved[temp]
        g = {}
        for c in rxn.compositions:
            try:
                g[c.reduced_formula] = at_temp.get_min_entry_by_formula(c.reduced_formula).energy_per_atom
            except KeyError:
                raise ValueError(f"no onset entry for {c.reduced_formula}") from None
        return sum(nu * c.num_atoms * g[c.reduced_formula]
                   for c, nu in zip(rxn.compositions, rxn.coefficients)) / rxn.num_atoms
    missing = [e.composition.reduced_formula for e in rxn.entries if not hasattr(e, "get_new_temperature")]
    if missing:
        raise ValueError(f"cannot evaluate the reaction energy at {temp:.0f} K: entries for {missing} have no "
                         "temperature dependence (use rxn_network Gibbs / experimental entries)")
    moved = ComputedReaction([e.get_new_temperature(temp) for e in rxn.entries], rxn.coefficients)
    shift = rxn.energy_per_atom - rxn.energy / rxn.num_atoms
    return moved.energy_per_atom + shift


@cache
def pgo_onset_entries(chemsys: str, phases: tuple = ()) -> GibbsEntrySet:
    """The energies the onset model was fit on: MP GGA/GGA+U entries with SISSO G^delta, NIST-JANAF data, no
    carbonate correction, observed polymorphs only (all kept, the lowest is taken at the dwell T); always including
    phases."""
    from ..utilities.get_entries import get_entries

    return get_entries(chemsys, ensure_phases=list(phases), thermo_types=["GGA_GGA+U"],
                       exclude_theoretical_phases=True, include_polymorphs=True, apply_carbonate_correction=False)


@cache
def pgo_reference_temperatures() -> dict:
    entries = json.loads(files("rxn_ca.reactions").joinpath(REFERENCE_TABLE).read_text())["entries"]
    return {process_composition(f): (v["t_ref"] + _C_TO_K, v["t_ref_proxy"] + _C_TO_K) for f, v in entries.items()}


def reference_temperatures(phase_set: SolidPhaseSet, phase: str):
    ref = pgo_reference_temperatures().get(phase)
    return ref if ref is not None else (phase_set.get_melting_point(phase),) * 2


def onset_temperature(phase_set: SolidPhaseSet, rxn: ComputedReaction, gases=None, dwell_from_proxy: bool = False,
                      entries: GibbsEntrySet = None, moved: dict = None) -> float:
    gases = phase_set.gas_phases if gases is None else gases
    solids = [c.reduced_formula for c in rxn.reactants if c.reduced_formula not in gases]
    refs = [reference_temperatures(phase_set, p) for p in solids]
    t_dwell = pgo_dwell_temperature(min(r[1 if dwell_from_proxy else 0] for r in refs))
    return pgo_onset_temperature([r[1] for r in refs], reaction_energy_at(rxn, t_dwell, entries, moved))


def onset_ratio(phase_set: SolidPhaseSet, rxn: ComputedReaction, temp: float, gases=None) -> float:
    return TAMMANN_FRACTION * temp / onset_temperature(phase_set, rxn, gases)


__all__ = [
    "PGO_B0",
    "PGO_B1",
    "PGO_B2",
    "PGO_B3",
    "PGO_SIGMA",
    "PGO_DWELL_RANGE_C",
    "TAMMANN_FRACTION",
    "onset_ratio",
    "onset_temperature",
    "pgo_dwell_temperature",
    "pgo_onset_entries",
    "pgo_onset_temperature",
    "pgo_reference_temperatures",
    "reaction_energy_at",
    "reference_temperatures",
]
