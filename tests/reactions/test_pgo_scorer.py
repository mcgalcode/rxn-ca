"""Tests for PGOScorer (reactions/scorers/diffusion.py). Everything runs offline: the onset entries are passed in
(the fixture's GGA+SISSO entries) and the transport data is the bundled Ba-Ti-O set."""

import json
import math

import pytest
from monty.json import MontyDecoder
from rxn_network.entries.entry_set import GibbsEntrySet
from rxn_network.reactions.reaction_set import ReactionSet

from rxn_ca.core.recipe import ReactionRecipe, ScoreTypes, _SCORE_TYPE_MAP
from rxn_ca.phases.gasses import DEFAULT_GASES
from rxn_ca.reactions import ReactionLibrary
from rxn_ca.reactions.onset import onset_temperature, pgo_reference_temperatures
from rxn_ca.reactions.scorers import PGOScorer, TammanScore
from rxn_ca.reactions.scorers import diffusion
from rxn_ca.utilities.get_scored_rxns import get_scored_rxns
from rxn_ca.utilities.transport import TransportDatabase

TEMP = 1200


@pytest.fixture(scope="module")
def batio(request):
    root = request.config.rootpath / "tests" / "integration"
    raw = json.load(open(root / "batio_enumeration.json"))
    phases = ReactionLibrary.from_file(str(root / "batio3_library.json")).phases
    ok = set(phases.phases)
    rxns = [r for r in MontyDecoder().process_decoded(raw["rxn_set"]).get_rxns()
            if all(c.reduced_formula in ok for c in r.compositions)]
    rset = ReactionSet.from_rxns(rxns)
    return rset, phases, GibbsEntrySet(rset.entries), TransportDatabase.from_chemsys("Ba-Ti-O")


def _scorer(batio, **kwargs):
    rset, phases, entries, tdb = batio
    kwargs = {"onset_entries": entries, "transport_db": tdb, **kwargs}
    return PGOScorer(phase_set=phases, entry_set=entries, temp=TEMP, **kwargs)


def _rxns(batio):
    return list(batio[0].set_new_temperature(TEMP).get_rxns())


def _n_solids(rxn):
    return len([c for c in rxn.reactants if c.reduced_formula not in DEFAULT_GASES])


def test_scores_are_finite_and_non_negative(batio):
    s = _scorer(batio)
    scores = [s.score(r) for r in _rxns(batio)]
    assert all(math.isfinite(x) and x >= 0 for x in scores)
    assert sum(x > 0 for x in scores) > 0


def test_uphill_reactions_score_zero(batio):
    s = _scorer(batio)
    uphill = [r for r in _rxns(batio) if r.energy_per_atom >= 0]
    assert uphill
    assert all(s.score(r) == 0.0 for r in uphill)


def test_t_star_is_fixed_under_an_energy_perturbation(batio):
    # T* takes its energy from onset_entries, never from the reaction (or a shift on it, as the UQ code applies)
    s = _scorer(batio)
    pairs = [r for r in _rxns(batio) if _n_solids(r) >= 2][:50]
    before = [s.onset_temperature(r) for r in pairs]
    for r in pairs:
        r.__dict__["energy_per_atom"] = r.energy_per_atom + 0.05
    assert [s.onset_temperature(r) for r in pairs] == before


def test_t_star_uses_the_onset_entries_and_the_proxy_dwell(batio):
    rset, phases, entries, _ = batio
    s = _scorer(batio)
    for r in [r for r in _rxns(batio) if _n_solids(r) >= 2][:20]:
        assert s.onset_temperature(r) == onset_temperature(phases, r, DEFAULT_GASES, dwell_from_proxy=True,
                                                           entries=entries)


def test_single_solid_reactant_uses_t_ref(batio):
    phases = batio[1]
    table = pgo_reference_temperatures()
    single = [r for r in _rxns(batio) if _n_solids(r) == 1]
    assert single
    s = _scorer(batio)
    for r in single:
        solid = next(c.reduced_formula for c in r.reactants if c.reduced_formula not in DEFAULT_GASES)
        expected = table[solid][0] if solid in table else phases.get_melting_point(solid)
        assert s.onset_temperature(r) == expected


def test_alpha_zero_drops_the_flux_term(batio):
    s = _scorer(batio, alpha=0)
    assert all(s.flux_factor(r) == 1.0 for r in _rxns(batio))


def test_no_transport_data_gives_flux_factor_one(batio):
    s = _scorer(batio, transport_db=TransportDatabase())
    assert s.flux_ref is None
    assert all(s.flux_factor(r) == 1.0 for r in _rxns(batio))


def test_product_without_transport_data_gives_flux_factor_one(batio):
    tdb = TransportDatabase()
    tdb.ingest([d for d in batio[3].docs if d.reduced_formula != "BaTiO3"])
    s = _scorer(batio, transport_db=tdb)
    assert s.flux_ref is not None
    to_batio3 = [r for r in _rxns(batio) if any(c.reduced_formula == "BaTiO3" for c in r.products)]
    assert to_batio3
    assert all(s.flux_factor(r) == 1.0 for r in to_batio3)


def test_onset_entries_default_to_pgo_onset_entries(batio, monkeypatch):
    calls = []
    monkeypatch.setattr(diffusion, "pgo_onset_entries", lambda chemsys, phases: calls.append((chemsys, phases))
                        or batio[2])
    s = _scorer(batio, onset_entries=None)
    assert s.onset_entries is batio[2]
    assert calls == [("Ba-O-Ti", tuple(sorted(batio[1].phases)))]


def test_get_scored_rxns_gives_the_reactions_entries_as_entry_set(batio):
    # no entry_set in scorer_kwargs: the reactions' own entries are used (the library's thermal model)
    rset, phases, entries, tdb = batio
    lib = get_scored_rxns(rset, temps=[TEMP], scorer_class=PGOScorer, phase_set=phases, parallel=False,
                          scorer_kwargs={"onset_entries": entries, "transport_db": tdb})
    assert len(lib.get_rxns_at_temp(TEMP).reactions) == len(rset)


def test_every_score_type_maps_to_a_scorer():
    assert set(_SCORE_TYPE_MAP) == set(ScoreTypes)
    assert _SCORE_TYPE_MAP[ScoreTypes.PGO_SCORER] is PGOScorer


def test_recipe_default_scorer_is_tamman_score():
    recipe = ReactionRecipe(heating_schedule=None, reactant_amounts={"BaO": 1, "TiO2": 1})
    assert recipe.get_score_class() is TammanScore
