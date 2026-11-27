"""Precursor Genome onset model (Walters, McDermott et al., "Beyond the Tammann rule", Model 1, Sci. Adv. draft 5).

A log-normal accelerated-failure-time fit of the reaction onset temperature of a precursor pair,

    ln T*[K] = b0 + b1 * min(T_ref,proxy)[K] + b2 * max(T_ref,proxy) / min(T_ref,proxy) + b3 * dE_rxn[eV/atom]

with T_ref,proxy the reference temperatures of the solid reactants (the decomposition product's melting point for
precursors that decompose first) and dE_rxn the reaction energy at the paper's dwell temperature, 2/3 of the lowest
reference temperature rounded down to 100 degC and clipped to 200-1100 degC. T* is the median predicted onset; the
log-normal scale is PGO_SIGMA. Reproduces the paper's in-situ validation (26 pairs): MAE 91 C (paper 88), R2 0.29
(0.30).

Reference temperatures are tabulated in onset_reference_temperatures.json (degC; the paper's Table 1 precursors plus
Ta2O5); phases not listed fall back to the phase set's melting points.
"""
from __future__ import annotations

import json
import math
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
_TABLE = None


def pgo_dwell_temperature(t_ref_min: float) -> float:
    """The Precursor Genome dwell temperature (K) for a lowest reference temperature t_ref_min (K): 2/3 of
    t_ref_min in K, converted to degC and rounded down to 100 degC, clipped to 200-1100 degC. The onset model's
    reaction energy is taken here."""
    t_c = 100 * math.floor((TAMMANN_FRACTION * t_ref_min - _C_TO_K) / 100)
    return min(max(t_c, PGO_DWELL_RANGE_C[0]), PGO_DWELL_RANGE_C[1]) + _C_TO_K


def pgo_onset_temperature(melting_points, energy_per_atom: float) -> float:
    """Predicted onset temperature T* (K) of a reaction (Precursor Genome Model 1).

    melting_points: (proxy) reference temperatures (K) of the reaction's solid reactants.
    energy_per_atom: reaction energy at the dwell temperature (pgo_dwell_temperature), eV/atom.
    """
    t_min, t_max = min(melting_points), max(melting_points)
    if t_min <= 0:
        raise ValueError(f"onset model needs positive reference temperatures, got {t_min} K")
    return math.exp(PGO_B0 + PGO_B1 * t_min + PGO_B2 * t_max / t_min + PGO_B3 * energy_per_atom)


def reaction_energy_at(rxn: ComputedReaction, temp: float) -> float:
    """Reaction energy (eV/atom) of rxn with its entries moved to temperature temp (K).

    Any shift applied to rxn.energy_per_atom on top of its entries' energies (e.g. an energy perturbation
    for UQ) is carried over unchanged.
    """
    missing = [e.composition.reduced_formula for e in rxn.entries if not hasattr(e, "get_new_temperature")]
    if missing:
        raise ValueError(f"cannot evaluate the reaction energy at {temp:.0f} K: entries for {missing} have no "
                         "temperature dependence (use rxn_network Gibbs / experimental entries)")
    moved = ComputedReaction([e.get_new_temperature(temp) for e in rxn.entries], rxn.coefficients)
    shift = rxn.energy_per_atom - rxn.energy / rxn.num_atoms
    return moved.energy_per_atom + shift


def pgo_reference_temperatures() -> dict:
    """formula -> (t_ref, t_ref_proxy) in K, from onset_reference_temperatures.json.

    t_ref is the precursor's first thermally accessible transition (sets the Tammann temperature and the dwell);
    t_ref_proxy is what the onset model's melting-point features use.
    """
    global _TABLE
    if _TABLE is None:
        raw = json.loads(files("rxn_ca.reactions").joinpath(REFERENCE_TABLE).read_text())
        _TABLE = {process_composition(f): (v["t_ref"] + _C_TO_K, v["t_ref_proxy"] + _C_TO_K)
                  for f, v in raw["entries"].items()}
    return _TABLE


def reference_temperatures(phase_set: SolidPhaseSet, phase: str):
    """(t_ref, t_ref_proxy) in K for a solid phase: the tabulated values if the table lists the phase, else the
    phase set's melting point for both."""
    table = pgo_reference_temperatures()
    if phase in table:
        return table[phase]
    mp = phase_set.get_melting_point(phase)
    return mp, mp


def onset_temperature(phase_set: SolidPhaseSet, rxn: ComputedReaction, gases=None, dwell_from_proxy: bool = False) -> float:
    """T* (K) of rxn: PGO Model 1 from its solid reactants' proxy reference temperatures and its reaction energy
    at the dwell temperature.

    dwell_from_proxy: take the dwell temperature from the proxy reference temperatures (e.g. CaO's melting point
    for CaCO3) instead of t_ref (CaCO3's 825 C decomposition), so the dwell and the T* features use the same
    reference. Off by default (the paper's rule)."""
    gases = phase_set.gas_phases if gases is None else gases
    solids = [c.reduced_formula for c in rxn.reactants if c.reduced_formula not in gases]
    refs = [reference_temperatures(phase_set, p) for p in solids]
    t_dwell = pgo_dwell_temperature(min(r[1 if dwell_from_proxy else 0] for r in refs))
    return pgo_onset_temperature([r[1] for r in refs], reaction_energy_at(rxn, t_dwell))


def onset_ratio(phase_set: SolidPhaseSet, rxn: ComputedReaction, temp: float, gases=None) -> float:
    """The scorers' onset argument: (2/3) * T / T*.

    The factor 2/3 puts T = T* where T / T_m = 2/3 used to be, so the existing onset functions (written for
    T / T_m) switch on at T*.
    """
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
