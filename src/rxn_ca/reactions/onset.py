"""3-Parameter Onset model for the Precursor Genome (Walters et al. arXiv:2611.23527 (2026))."""
from __future__ import annotations

import json
import math
from functools import cache
from importlib.resources import files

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


def reaction_energy_at(rxn: ComputedReaction, temp: float) -> float:
    missing = [e.composition.reduced_formula for e in rxn.entries if not hasattr(e, "get_new_temperature")]
    if missing:
        raise ValueError(f"cannot evaluate the reaction energy at {temp:.0f} K: entries for {missing} have no "
                         "temperature dependence (use rxn_network Gibbs / experimental entries)")
    moved = ComputedReaction([e.get_new_temperature(temp) for e in rxn.entries], rxn.coefficients)
    shift = rxn.energy_per_atom - rxn.energy / rxn.num_atoms
    return moved.energy_per_atom + shift


@cache
def pgo_reference_temperatures() -> dict:
    entries = json.loads(files("rxn_ca.reactions").joinpath(REFERENCE_TABLE).read_text())["entries"]
    return {process_composition(f): (v["t_ref"] + _C_TO_K, v["t_ref_proxy"] + _C_TO_K) for f, v in entries.items()}


def reference_temperatures(phase_set: SolidPhaseSet, phase: str):
    ref = pgo_reference_temperatures().get(phase)
    return ref if ref is not None else (phase_set.get_melting_point(phase),) * 2


def onset_temperature(phase_set: SolidPhaseSet, rxn: ComputedReaction, gases=None, dwell_from_proxy: bool = False) -> float:
    gases = phase_set.gas_phases if gases is None else gases
    solids = [c.reduced_formula for c in rxn.reactants if c.reduced_formula not in gases]
    refs = [reference_temperatures(phase_set, p) for p in solids]
    t_dwell = pgo_dwell_temperature(min(r[1 if dwell_from_proxy else 0] for r in refs))
    return pgo_onset_temperature([r[1] for r in refs], reaction_energy_at(rxn, t_dwell))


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
    "pgo_onset_temperature",
    "pgo_reference_temperatures",
    "reaction_energy_at",
    "reference_temperatures",
]
