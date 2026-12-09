"""Tests for the Precursor Genome onset model (reactions/onset.py). Everything runs offline."""

import math

import pytest
from pymatgen.core import Composition
from rxn_network.entries.entry_set import GibbsEntrySet
from rxn_network.entries.gibbs import GibbsComputedEntry
from rxn_network.reactions.computed import ComputedReaction

from rxn_ca.reactions import onset
from rxn_ca.reactions.onset import (
    PGO_B0,
    PGO_B1,
    PGO_B2,
    PGO_B3,
    pgo_dwell_temperature,
    pgo_onset_temperature,
    reaction_energy_at,
)

_C_TO_K = 273.15


def _entry(formula, energy, entry_id):
    return GibbsComputedEntry(Composition(formula), formation_energy_per_atom=energy,
                              volume_per_atom=10.0, temperature=300, entry_id=entry_id)


def _rxn():
    """SrO + TiO2 -> SrTiO3 as a ComputedReaction; its own entries' energies are placeholders."""
    return ComputedReaction.balance([_entry("SrO", -3.0, "r1"), _entry("TiO2", -3.2, "r2")],
                                    [_entry("SrTiO3", -3.5, "p1")])


def test_dwell_temperature_floors_to_100C_and_clamps():
    # 2/3 of 1373 K is 642 degC: floored to 600 degC
    assert pgo_dwell_temperature(1373) == 600 + _C_TO_K
    # low t_ref clamps at 200 degC, high at 1100 degC
    assert pgo_dwell_temperature(500) == 200 + _C_TO_K
    assert pgo_dwell_temperature(3000) == 1100 + _C_TO_K


def test_onset_model_formula():
    t = pgo_onset_temperature([1100.0, 1900.0], -0.25)
    assert t == pytest.approx(math.exp(PGO_B0 + PGO_B1 * 1100 + PGO_B2 * 1900 / 1100 + PGO_B3 * -0.25))
    with pytest.raises(ValueError):
        pgo_onset_temperature([0.0, 1900.0], -0.25)


def test_reaction_energy_uses_the_lowest_polymorph():
    base = [_entry("SrO", -3.0, "a"), _entry("TiO2", -3.2, "b"), _entry("SrTiO3", -3.5, "c")]
    low = _entry("TiO2", -3.4, "b2")  # a lower TiO2 polymorph

    e_base = reaction_energy_at(_rxn(), 873.15, GibbsEntrySet(base))
    e_low = reaction_energy_at(_rxn(), 873.15, GibbsEntrySet([*base, low]))
    e_high = reaction_energy_at(_rxn(), 873.15, GibbsEntrySet([*base, _entry("TiO2", -3.0, "b3")]))

    # a lower polymorph of a reactant makes the reaction less favorable; a higher one changes nothing
    assert e_low > e_base
    assert e_high == pytest.approx(e_base)


def test_reaction_energy_missing_formula():
    entries = GibbsEntrySet([_entry("SrO", -3.0, "a"), _entry("TiO2", -3.2, "b")])
    with pytest.raises(ValueError, match="no onset entry for SrTiO3"):
        reaction_energy_at(_rxn(), 873.15, entries)


def test_entries_at_temps_moves_the_entries_once_per_temperature(monkeypatch):
    entries = GibbsEntrySet([_entry("SrO", -3.0, "a"), _entry("TiO2", -3.2, "b"), _entry("SrTiO3", -3.5, "c")])
    calls = []
    original = GibbsEntrySet.get_entries_with_new_temperature

    def counting(self, temp):
        calls.append(temp)
        return original(self, temp)

    monkeypatch.setattr(GibbsEntrySet, "get_entries_with_new_temperature", counting)

    entries_at_temps = {}
    without_cache = reaction_energy_at(_rxn(), 873.15, entries)
    for _ in range(3):
        assert reaction_energy_at(_rxn(), 873.15, entries, entries_at_temps) == pytest.approx(without_cache)
    reaction_energy_at(_rxn(), 973.15, entries, entries_at_temps)

    # one move per temperature with the dict (plus the uncached call), not one per reaction
    assert calls == [873.15, 873.15, 973.15]
    assert sorted(entries_at_temps) == [873.15, 973.15]


def test_onset_temperature_passes_entries_at_temps(monkeypatch):
    seen = {}

    def fake_energy(rxn, temp, entries=None, entries_at_temps=None):
        seen.update(temp=temp, entries_at_temps=entries_at_temps)
        return -0.25

    monkeypatch.setattr(onset, "reaction_energy_at", fake_energy)
    refs = onset.pgo_reference_temperatures()
    assert Composition("SrCO3").reduced_formula in refs and Composition("TiO2").reduced_formula in refs

    rxn = ComputedReaction.balance([_entry("SrCO3", -3.4, "r1"), _entry("TiO2", -3.2, "r2")],
                                   [_entry("SrTiO3", -3.5, "p1"), _entry("CO2", -1.0, "p2")])
    entries_at_temps = {}
    t = onset.onset_temperature(None, rxn, gases=["CO2", "O2"], dwell_from_proxy=True, entries_at_temps=entries_at_temps)

    t_mins = [refs[Composition(f).reduced_formula][1] for f in ("SrCO3", "TiO2")]
    assert seen["entries_at_temps"] is entries_at_temps
    assert seen["temp"] == pgo_dwell_temperature(min(t_mins))
    assert t == pytest.approx(pgo_onset_temperature(t_mins, -0.25))
