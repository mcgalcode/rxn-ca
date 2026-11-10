from __future__ import annotations

import math
from abc import ABC, abstractmethod
from typing import Optional

from rxn_network.reactions.computed import ComputedReaction

from ...phases.gasses import DEFAULT_GASES
from ...phases.solid_phase_set import SolidPhaseSet

KB = 8.6173303e-5  # Boltzmann constant in eV/K
Na = 6.02214076e23  # Avogadro's number


def softplus(x):
    return 1 / 3 * math.log(1 + math.exp(3 * x))


def tamman_score_exp(t_tm_ratio):
    return math.exp(4.82 * (t_tm_ratio) - 3.21)


def tamman_score_softplus(t_tm_ratio):
    return math.log(1 + math.exp(14 * (t_tm_ratio - 0.8)))


def huttig_score_exp(t_tm_ratio):
    return math.exp(2.41 * (t_tm_ratio) - 0.8)


def huttig_score_softplus(t_tm_ratio):
    return 0.25 * math.log(1 + math.exp(30 * (t_tm_ratio - 0.33)))


def erf(x):
    return 0.5 * (1 + math.erf(-35 * (x + 0.03)))


# Precursor Genome onset model (Walters, McDermott et al., "Beyond the Tammann rule", Model 1, Sci. Adv. draft 5):
# a log-normal accelerated-failure-time fit of the reaction onset temperature of a precursor pair,
#     ln T*[K] = b0 + b1 * min(T_ref,proxy)[K] + b2 * max(T_ref,proxy) / min(T_ref,proxy) + b3 * dE_rxn[eV/atom]
# with T_ref,proxy the reference temperatures of the solid reactants (the decomposition product's melting point
# for precursors that decompose first) and dE_rxn the reaction energy at the paper's dwell temperature,
# 2/3 of the lowest reference temperature rounded down to 100 degC and clipped to 200-1100 degC (see
# pgo_reference_temperatures, pgo_dwell_temperature). T* is the median predicted onset; the log-normal scale
# is PGO_SIGMA. Reproduces the paper's in-situ validation (26 pairs): MAE 91 C (paper 88), R2 0.29 (0.30).
PGO_B0 = 5.884
PGO_B1 = 3.66e-4     # 1/K
PGO_B2 = 0.203
PGO_B3 = 1.21        # 1/(eV/atom)
PGO_SIGMA = 0.305
TAMMANN_FRACTION = 2 / 3
PGO_DWELL_RANGE_C = (200, 1100)
_C_TO_K = 273.15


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


_PGO_TABLE = None


def pgo_reference_temperatures() -> dict:
    """formula -> (t_ref, t_ref_proxy) in K, from reactions/pgo_reference_temperatures.json.

    t_ref is the precursor's first thermally accessible transition (sets the Tammann temperature);
    t_ref_proxy is what the onset model's melting-point features use.
    """
    global _PGO_TABLE
    if _PGO_TABLE is None:
        import json
        from importlib.resources import files

        from ...phases.solid_phase_set import process_composition

        raw = json.loads(files("rxn_ca.reactions").joinpath("pgo_reference_temperatures.json").read_text())
        _PGO_TABLE = {process_composition(f): (v["t_ref"] + _C_TO_K, v["t_ref_proxy"] + _C_TO_K)
                      for f, v in raw["entries"].items()}
    return _PGO_TABLE


def reference_temperatures(phase_set: SolidPhaseSet, phase: str):
    """(t_ref, t_ref_proxy) in K for a solid phase: the Precursor Genome table if it lists the phase,
    else the phase set's melting point for both."""
    table = pgo_reference_temperatures()
    if phase in table:
        return table[phase]
    mp = phase_set.get_melting_point(phase)
    return mp, mp


def onset_ratio(phase_set: SolidPhaseSet, rxn: ComputedReaction, temp: float, gases=None) -> float:
    """The scorers' onset argument: (2/3) * T / T*.

    T* is the predicted onset temperature (pgo_onset_temperature) from the reactants' proxy reference
    temperatures and the reaction energy at the dwell temperature (pgo_dwell_temperature).
    Reference temperatures come from the Precursor Genome table, else the phase set's melting points.
    The factor 2/3 puts T = T* where T / T_m = 2/3 used to be, so the existing onset functions (written for
    T / T_m) switch on at T*.
    """
    gases = phase_set.gas_phases if gases is None else gases
    solids = [c.reduced_formula for c in rxn.reactants if c.reduced_formula not in gases]
    refs = [reference_temperatures(phase_set, p) for p in solids]
    t_dwell = pgo_dwell_temperature(min(r[0] for r in refs))
    t_star = pgo_onset_temperature([r[1] for r in refs], reaction_energy_at(rxn, t_dwell))
    return TAMMANN_FRACTION * temp / t_star


class BasicScore(ABC):
    def __init__(self, phase_set: SolidPhaseSet, temp: Optional[int] = None):
        self.phases = phase_set
        self.temp = temp

    @abstractmethod
    def score(self, rxn: ComputedReaction):
        pass


class TammanHuttigScoreExponential(BasicScore):
    # https://en.wikipedia.org/wiki/Tammann_and_H%C3%BCttig_temperatures

    def score(self, rxn: ComputedReaction):
        phases = [c.reduced_formula for c in rxn.reactants]
        non_gasses = [p for p in phases if p not in DEFAULT_GASES]
        mps = [self.phases.get_melting_point(p) for p in non_gasses]
        min_mp = min(mps)

        delta_g_adjustment = softplus(-(2 * rxn.energy_per_atom + 0.8))

        if len(non_gasses) < len(phases):
            return huttig_score_exp(self.temp / min_mp) * delta_g_adjustment
        return tamman_score_exp(onset_ratio(self.phases, rxn, self.temp, DEFAULT_GASES)) * delta_g_adjustment


class TammanHuttigScoreSoftplus(BasicScore):
    # https://en.wikipedia.org/wiki/Tammann_and_H%C3%BCttig_temperatures

    def score(self, rxn: ComputedReaction):
        phases = [c.reduced_formula for c in rxn.reactants]
        non_gasses = [p for p in phases if p not in DEFAULT_GASES]
        mps = [self.phases.get_melting_point(p) for p in non_gasses]
        min_mp = min(mps)

        delta_g_adjustment = softplus(-(2 * rxn.energy_per_atom + 0.8))

        if len(non_gasses) < len(phases):
            return huttig_score_softplus(self.temp / min_mp) * delta_g_adjustment
        return tamman_score_softplus(onset_ratio(self.phases, rxn, self.temp, DEFAULT_GASES)) * delta_g_adjustment


class TammanHuttigScoreErf(BasicScore):
    # https://en.wikipedia.org/wiki/Tammann_and_H%C3%BCttig_temperatures

    def score(self, rxn: ComputedReaction):
        phases = [c.reduced_formula for c in rxn.reactants]
        non_gasses = [p for p in phases if p not in self.phases.gas_phases]
        mps = [self.phases.get_melting_point(p) for p in non_gasses]
        min_mp = min(mps)

        delta_g_adjustment = erf(rxn.energy_per_atom)

        if len(non_gasses) == 1:
            return huttig_score_softplus(self.temp / min_mp) * delta_g_adjustment
        return tamman_score_softplus(onset_ratio(self.phases, rxn, self.temp)) * delta_g_adjustment


class GibbsErfScore(BasicScore):
    def score(self, rxn: ComputedReaction):
        return erf(rxn.energy_per_atom)


class TammanScore(BasicScore):
    # https://en.wikipedia.org/wiki/Tammann_and_H%C3%BCttig_temperatures

    def score(self, rxn: ComputedReaction):
        delta_g_adjustment = erf(rxn.energy_per_atom)
        return tamman_score_softplus(onset_ratio(self.phases, rxn, self.temp)) * delta_g_adjustment


class ConstantScore(BasicScore):
    def score(self, _):
        return 1.0


class TammanTightLinear(BasicScore):
    def score(self, rxn: ComputedReaction):
        def _score(x):
            return 1 / 2 * (1 + math.erf(20 * (x - 0.6))) * (1 / 0.6 * x)

        delta_g_adjustment = erf(rxn.energy_per_atom)
        return _score(onset_ratio(self.phases, rxn, self.temp)) * delta_g_adjustment
