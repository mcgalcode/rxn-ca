from __future__ import annotations

from typing import Optional

import numpy as np
from pymatgen.core import Composition
from rxn_network.entries.entry_set import GibbsEntrySet
from rxn_network.reactions.computed import ComputedReaction
from rxn_network.thermo.chempot_diagram import ChemicalPotentialDiagram

from ...phases.gasses import DEFAULT_GASES
from ...phases.solid_phase_set import SolidPhaseSet
from ...utilities.transport import TransportDatabase
from ..onset import onset_temperature, pgo_onset_entries, reference_temperatures
from .core import KB, Na, BasicScore, erf, pgo_score_softplus, scaled_linear, softplus, tamman_score_softplus

FLUX_REF_OFFSET = -0.6

class DiffusionScorer(BasicScore):
    """
    A scorer that uses the diffusion coefficients of the species in the reaction to score the reaction.

    Args:
        phase_set: Phase set for volumes and melting points.
        entry_set: Gibbs entries.
        temp: Temperature (K).
        precursor_size: Precursor size in meters (default 1e-8).
        scale_factor: Scales flux contribution (default 5e12).
        chemsys: Chemical system string for transport data.
        self_diffusion: If True, use self Onsager tensor for fluxes.
        tamman_factor: Multiplier on T/Tm for onset factor.
        mode: How to pick chemical-potential distance between reactant domains ('min'|'max'|'mean').
        transport_db: TransportDatabase to use instead of the default.
    """

    # https://arxiv.org/abs/2501.08560 (Section 4.5)

    def __init__(
        self,
        phase_set: SolidPhaseSet,
        entry_set: GibbsEntrySet,
        temp: int,
        precursor_size: float = 1e-8,
        scale_factor: float = 5e12,
        chemsys: Optional[list[str] | str] = None,
        self_diffusion: bool = False,
        tamman_factor: float = 1.0,
        mode: str = "min",
        transport_db: Optional[TransportDatabase] = None,
    ):
        self.phase_set = phase_set
        self.temp = temp
        self.chem_pot_diagram = ChemicalPotentialDiagram(
            entry_set.get_entries_with_new_temperature(self.temp)
        )
        self.max_flux = 1e20 * KB * self.temp
        self.min_flux = 1e8 * KB * self.temp
        self.chemsys = chemsys if chemsys else self.chem_pot_diagram.chemical_system
        self.precursor_size = precursor_size
        self.scale_factor = scale_factor
        self.mode = mode
        self.tamman_factor = tamman_factor
        self.self_diffusion = self_diffusion
        self.transport_db: TransportDatabase = transport_db if transport_db else TransportDatabase.from_chemsys(self.chemsys)

    def score(self, reaction: ComputedReaction):
        dG = reaction.energy_per_atom

        phases = [c.reduced_formula for c in reaction.reactants]
        non_gasses = [p for p in phases if p not in DEFAULT_GASES]
        mps = [self.phase_set.get_melting_point(p) for p in non_gasses]
        min_mp = np.min(mps)

        system_factor = (
            1 / self.precursor_size**2 / self.scale_factor / Na / KB / self.temp
        )

        onset_factor = tamman_score_softplus(self.temp / min_mp * self.tamman_factor)

        if dG > 0.01:
            return erf(dG) * onset_factor

        if len(reaction.reactants) > 1:
            reactants_dict = {c.reduced_formula: v for c, v in reaction.reactant_coeffs.items()}
            products_dict = {c.reduced_formula: v for c, v in reaction.product_coeffs.items()}
        else:
            reactants_dict = {c.reduced_formula: -v for c, v in reaction.product_coeffs.items()}
            products_dict = {c.reduced_formula: -v for c, v in reaction.reactant_coeffs.items()}

        mu_dict = mu_distance(list(reactants_dict.keys()), self.chem_pot_diagram, self.mode)

        all_fluxes = []
        mol_normalizer = sum(products_dict.values())

        for p, coeff in products_dict.items():
            el_fraction = {el: 0.0 for el in self.chem_pot_diagram.chemical_system.split("-")}
            for sp in Composition(p).elements:
                el_fraction[sp.symbol] = Composition(p).get_atomic_fraction(sp)

            vol = self.phase_set.get_vol(p)

            if p not in DEFAULT_GASES:
                melt_pt = self.phase_set.get_melting_point(p)
                if self.temp > melt_pt:
                    K_d = sum(
                        abs(self.max_flux / el_fraction[sp] * vol)
                        for sp in el_fraction
                        if el_fraction[sp] > 0
                    )
                    all_fluxes.append(K_d * coeff / mol_normalizer)
                    continue

            fluxes = self.transport_db.compute_fluxes(
                formula=Composition(p).reduced_formula,
                temperature=float(self.temp),
                mu=mu_dict,
                self_transport=self.self_diffusion,
            )
            K_d = sum(
                abs(fluxes[sp] / el_fraction[sp] / vol)
                for sp in fluxes
                if el_fraction.get(sp, 0.0) > 0
            )
            all_fluxes.append(K_d * coeff / mol_normalizer)

        selected_flux = np.max(all_fluxes)

        selectivity_factor = selected_flux * system_factor * erf(dG)
        selectivity_factor = (
            softplus(selectivity_factor)
            if selectivity_factor < 2
            else selectivity_factor
        )
        score = onset_factor * selectivity_factor
        return score if score < 20 else 20


class PGOScorer(BasicScore):
    """
    A scorer that uses the Precursor Genome onset model and the diffusion coefficients (through a relative flux term) 
    of the species in the reaction to score the reaction. The form for this scorer is:
    
        score = pgo_score_softplus(T / T*) x scaled_linear(dG) x (K_D / K_ref) ** alpha

    T* is fixed per reaction: its reaction energy comes from onset_entries (the GGA/GGA+U + SISSO energies the onset
    model was fit on), never from the library's thermal model or an energy perturbation of the reaction.

    Args:
        phase_set: Phase set for volumes and melting points.
        entry_set: Gibbs entries of the library's thermal model (chemical potentials for the flux term).
        temp: Temperature (K).
        onset_entries: Entries for the onset model's reaction energy (default: pgo_onset_entries for the chemical
            system, fetched from MP).
        chemsys: Chemical system for the transport data.
        transport_db: TransportDatabase to use instead of the default.
        transport_interpolation: interpolation of the bundled transport data when transport_db is not given
            ('arrhenius' (default) | 'nearest'; see TransportDatabase).
        self_diffusion: If True, use self Onsager tensor for fluxes.
        mode: How to pick chemical-potential distance between reactant domains ('min'|'max'|'mean').
        alpha: Power on K_D / K_ref (default 1).
        gate_scale: dG at which the gate is 1 (eV/atom, default 0.15).
    """

    def __init__(
        self,
        phase_set: SolidPhaseSet,
        entry_set: GibbsEntrySet,
        temp: int,
        chemsys: Optional[list[str] | str] = None,
        transport_db: Optional[TransportDatabase] = None,
        transport_interpolation: str = "arrhenius",
        self_diffusion: bool = True,
        mode: str = "min",
        alpha: float = 1.0,
        gate_scale: float = 0.15,
        onset_entries: Optional[GibbsEntrySet] = None,
    ):
        self.phase_set = phase_set
        self.phases = phase_set
        self.temp = temp
        self.chem_pot_diagram = ChemicalPotentialDiagram(entry_set.get_entries_with_new_temperature(self.temp))
        self.chemsys = chemsys if chemsys else self.chem_pot_diagram.chemical_system
        self.transport_db = (transport_db if transport_db is not None
                             else TransportDatabase.from_chemsys(self.chemsys, interpolation=transport_interpolation))
        self.self_diffusion = self_diffusion
        self.mode = mode
        self.alpha = alpha
        self.gate_scale = gate_scale
        self.flux_ref = self.flux_reference()
        self.onset_entries = (onset_entries if onset_entries is not None else pgo_onset_entries(
            "-".join(sorted({el.symbol for e in entry_set for el in e.composition.elements})),
            tuple(sorted(phase_set.phases))))
        self._onset_moved = {}  # onset_entries moved to each dwell temperature, filled as reactions are scored

    def flux_reference(self) -> Optional[float]:
        """K_ref for the chemical system; None if no solid of the phase set has transport data."""
        els = self.chem_pot_diagram.chemical_system.split("-")
        k = []
        for p in self.phase_set.phases:
            if p in DEFAULT_GASES or p not in self.transport_db.available_formulas:
                continue
            comp = Composition(p)
            J = self.transport_db.compute_fluxes(formula=comp.reduced_formula, temperature=float(self.temp),
                                                 mu={e: 1.0 for e in els}, self_transport=self.self_diffusion)
            k.append(sum(abs(J[sp]) / comp[sp] for sp in J if comp[sp] > 0))
        return 10 ** FLUX_REF_OFFSET * float(np.median(k)) if k else None

    def flux(self, rxn: ComputedReaction) -> float:
        """K_D of rxn."""
        if len(rxn.reactants) > 1:
            reac = {c.reduced_formula: v for c, v in rxn.reactant_coeffs.items()}
            prod = {c.reduced_formula: v for c, v in rxn.product_coeffs.items()}
        else:
            reac = {c.reduced_formula: -v for c, v in rxn.product_coeffs.items()}
            prod = {c.reduced_formula: -v for c, v in rxn.reactant_coeffs.items()}
        try:
            mu = mu_distance(list(reac), self.chem_pot_diagram, self.mode)
        except (KeyError, ValueError):
            return float("nan")
        norm = sum(prod.values())
        out = []
        for p, coeff in prod.items():
            if p in DEFAULT_GASES:
                continue
            comp = Composition(p)
            if comp.reduced_formula not in self.transport_db.available_formulas:
                return float("nan")
            J = self.transport_db.compute_fluxes(formula=comp.reduced_formula, temperature=float(self.temp), mu=mu,
                                                 self_transport=self.self_diffusion)
            out.append(sum(abs(J[sp]) / comp[sp] for sp in J if comp[sp] > 0) * coeff / norm)
        return float(max(out)) if out else float("nan")

    def flux_factor(self, rxn: ComputedReaction) -> float:
        if self.alpha == 0 or self.flux_ref is None:
            return 1.0
        f = self.flux(rxn)
        return (f / self.flux_ref) ** self.alpha if (np.isfinite(f) and f > 0) else 1.0

    def onset_temperature(self, rxn: ComputedReaction) -> float:
        """T* (K): the pairwise PGO model for >= 2 solid reactants, else the solid's t_ref (or melting point)."""
        solids = [c.reduced_formula for c in rxn.reactants if c.reduced_formula not in DEFAULT_GASES]
        if len(solids) >= 2:
            return onset_temperature(self.phase_set, rxn, DEFAULT_GASES, dwell_from_proxy=True,
                                     entries=self.onset_entries, moved=self._onset_moved)
        return reference_temperatures(self.phase_set, solids[0])[0]

    def score(self, rxn: ComputedReaction):
        gate = scaled_linear(rxn.energy_per_atom, self.gate_scale)
        if gate == 0:
            return 0.0
        onset = pgo_score_softplus(self.temp / self.onset_temperature(rxn))
        return onset * gate * self.flux_factor(rxn)


def mu_distance(
    phases: list, chempot: ChemicalPotentialDiagram, mode: str = "min"
) -> dict[str, float]:
    """
    Compute the chemical potential distance vector between the stability domains
    of two phases and return it as a mapping of element symbol -> mu distance (eV).
    """
    if len(phases) > 2:
        phases = [p for p in phases if p not in DEFAULT_GASES]
        if len(phases) > 2:
            raise ValueError(
                "Only works for reactions between two solids or a solid and a gas"
            )

    domains = []
    for phase in phases:
        if phase in list(chempot.domains.keys()):
            domains.append(chempot.domains[phase])
        else:
            domains.append(chempot.metastable_domains[phase])

    if mode == "max":
        max_distance = 0
        ind_1, ind_2 = 0, 0
        for node1 in range(len(domains[0])):
            for node2 in range(len(domains[1])):
                distance = np.linalg.norm(domains[0][node1] - domains[1][node2])
                if distance > max_distance:
                    max_distance = distance
                    ind_1, ind_2 = node1, node2
        mu_vec = domains[0][ind_1] - domains[1][ind_2]

    elif mode == "min":
        min_distance = 1000
        ind_1, ind_2 = 0, 0
        for node1 in range(len(domains[0])):
            for node2 in range(len(domains[1])):
                distance = np.linalg.norm(domains[0][node1] - domains[1][node2])
                if distance < min_distance:
                    min_distance = distance
                    ind_1, ind_2 = node1, node2
        mu_vec = domains[0][ind_1] - domains[1][ind_2]

    elif mode == "mean":
        mu_vec = np.mean(domains[0], axis=0) - np.mean(domains[1], axis=0)

    else:
        raise ValueError(f"Unknown mode={mode!r}")

    return {str(el): float(val) for el, val in zip(chempot.elements, mu_vec)}
