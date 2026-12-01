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
from ..onset import onset_temperature, reference_temperatures
from .core import KB, Na, BasicScore, erf, onset_ratio, pgo_score_softplus, scaled_linear, softplus, tamman_score_softplus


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
        tamman_factor: Multiplier on the onset argument (2/3) T/T* (see core.onset_ratio).
        mode: How to pick chemical-potential distance between reactant domains ('min'|'max'|'mean').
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
        self.transport_db: TransportDatabase = TransportDatabase.from_chemsys(self.chemsys)

    def score(self, reaction: ComputedReaction):
        dG = reaction.energy_per_atom

        system_factor = (
            1 / self.precursor_size**2 / self.scale_factor / Na / KB / self.temp
        )

        onset_factor = tamman_score_softplus(
            onset_ratio(self.phase_set, reaction, self.temp, DEFAULT_GASES) * self.tamman_factor
        )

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


# log10 gap between the phase-only flux reference and the median K_D of the favourable reactions, averaged over the
# in-situ XRD benchmark systems (13 systems, 800-1373 K, self tensor; scatter 0.4 decades).
FLUX_REF_OFFSET = -0.6


class PGOScorer(BasicScore):
    """Precursor Genome onset x linear driving-force gate x relative ionic flux.

        score = pgo_score_softplus(T / T*) x scaled_linear(dG) x (K_D / K_ref) ** alpha

    Every factor depends only on the reaction and on what the scorer is built with (phase set, entries, transport
    data, temperature), so reactions can be scored one at a time.

    T*       Two or more solid reactants: Precursor Genome onset temperature (rxn_ca.reactions.onset.onset_temperature).
             One solid reactant (decompositions, transformations): that solid's t_ref if the reference table lists it
             (e.g. CaCO3 825 C), else its melting point.
    K_D      flux through the product's amorphous interphase: J = L . dmu (dmu = chemical-potential distance between
             the reactants' stability domains, `mode`), K_D = max over solid products of
             sum_i |J_i| / n_i x coeff / sum(product coeffs), with n_i the atoms of species i per formula unit and the
             product coefficients including gases (so routes that release more gas weigh less).
             If a product has no transport data, the reaction's flux factor is 1.
    K_ref    10 ** flux_ref_offset x the median, over the phase set's solids with transport data, of
             sum_i |J_i| / n_i at unit dmu (1 eV on every element of the chemical system). It is built from the phases
             and the transport data the scorer is given, not from the reactions. With no transport data at all the
             flux factor is 1 (onset x gate).
    alpha    0 drops the flux term.

    Args:
        phase_set: Phase set (volumes, melting points).
        entry_set: Gibbs entries (chemical-potential diagram at `temp`).
        temp: Temperature (K).
        chemsys: Chemical system for the transport data (default: the entries').
        transport_db: TransportDatabase to use instead of TransportDatabase.from_chemsys(chemsys).
        transport_interpolation: interpolation of the bundled transport data when transport_db is not given
            ('arrhenius' (default) | 'nearest'; see TransportDatabase).
        self_diffusion: Use the self (diagonal) Onsager tensor (default) or the full tensor.
        mode: Chemical-potential distance between the reactant domains ('min' | 'max' | 'mean').
        alpha: Power on K_D / K_ref (default 1).
        gate_scale: dG at which the gate is 1 (eV/atom, default 0.15).
        onset_center, onset_k: pgo_score_softplus parameters (default 1.30, 28).
        dwell_from_proxy: onset_temperature option (default True).
        flux_ref_offset: log10 offset of K_ref (default FLUX_REF_OFFSET = -0.6, which puts K_ref at the typical K_D
            of favourable reactions on the XRD benchmark).

    The K_D form (1 / n_i, product weight with gases) was chosen on the in-situ XRD benchmark (28 runs) and the
    Ba-Ti-O reactions of the ion-correlations paper; the paper's Eq. 7 has x V / n_i instead (with the volume per atom
    nearly constant, the two differ by about 1 / N, N = atoms per formula unit). On the benchmark, K_ref gives the same
    end states and onset / sequence metrics within one run as normalising by the median K_D of the reaction set.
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
        onset_center: float = 1.30,
        onset_k: float = 28.0,
        dwell_from_proxy: bool = True,
        flux_ref_offset: float = FLUX_REF_OFFSET,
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
        self.onset_center = onset_center
        self.onset_k = onset_k
        self.dwell_from_proxy = dwell_from_proxy
        self.flux_ref_offset = flux_ref_offset
        self.flux_ref = self.flux_reference()

    def flux_reference(self) -> Optional[float]:
        """K_ref (see the class docstring); None if no solid of the phase set has transport data."""
        els = self.chem_pot_diagram.chemical_system.split("-")
        k = []
        for p in self.phase_set.phases:
            if p in DEFAULT_GASES or p not in self.transport_db.available_formulas:
                continue
            comp = Composition(p)
            J = self.transport_db.compute_fluxes(formula=comp.reduced_formula, temperature=float(self.temp),
                                                 mu={e: 1.0 for e in els}, self_transport=self.self_diffusion)
            k.append(sum(abs(J[sp]) / comp[sp] for sp in J if comp[sp] > 0))
        return 10 ** self.flux_ref_offset * float(np.median(k)) if k else None

    def flux(self, rxn: ComputedReaction) -> float:
        """K_D of rxn (nan if it cannot be computed or a product has no transport data)."""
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
            return onset_temperature(self.phase_set, rxn, DEFAULT_GASES, self.dwell_from_proxy)
        return reference_temperatures(self.phase_set, solids[0])[0]

    def score(self, rxn: ComputedReaction):
        gate = scaled_linear(rxn.energy_per_atom, self.gate_scale)
        if gate == 0:
            return 0.0
        onset = pgo_score_softplus(self.temp / self.onset_temperature(rxn), self.onset_center, self.onset_k)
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
