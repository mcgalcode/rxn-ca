from rxn_network.entries.entry_set import GibbsEntrySet
from rxn_network.reactions.reaction_set import ReactionSet

from ..core import HeatingSchedule
from ..phases import SolidPhaseSet

from ..reactions import ReactionLibrary, ScoredReaction, ScoredReactionSet, score_rxns
from ..reactions.scorers.core import BasicScore, TammanScore

from typing import List

import inspect
import multiprocessing as mp

_scoring_globals = {}

def fn(temp):
    score_class = _scoring_globals.get('score_class')
    phase_set = _scoring_globals.get('phase_set')
    rxn_set  = _scoring_globals.get('base_rxns')

    scorer = score_class(temp=temp, phase_set=phase_set, **_scoring_globals.get('scorer_kwargs', {}))
    if _scoring_globals.get("rxns_at_tmps") is None:
        rset = rxn_set.set_new_temperature(temp)
    else:
        rset = _scoring_globals.get("rxns_at_tmps").get(temp)

    scored_rxns: List[ScoredReaction] = score_rxns(rset, scorer, phase_set=phase_set)
    scored_rset = ScoredReactionSet(scored_rxns, phase_set)
    return scored_rset

def get_scored_rxns(rxn_set: ReactionSet,
                    heating_sched: HeatingSchedule = None,
                    temps: List = None,
                    scorer_class: BasicScore = TammanScore,
                    phase_set: SolidPhaseSet = None,
                    rxns_at_temps = None,
                    scorer_kwargs: dict = {},
                    parallel=True,
                    existing_lib: ReactionLibrary = None):
    """Score reactions at specified temperatures.

    Args:
        rxn_set: Base reaction set from rxn_network
        heating_sched: Heating schedule to extract temperatures from
        temps: List of temperatures (alternative to heating_sched)
        scorer_class: Scorer class to use (default: TammanScore)
        phase_set: Phase set with volume and melting point data
        rxns_at_temps: Pre-computed temperature-specific reactions (optional)
        scorer_kwargs: Additional kwargs for scorer
        parallel: Whether to score in parallel (default: True)
        existing_lib: Existing ReactionLibrary to reuse scored temps from.
            Only temperatures not in existing_lib will be scored.

    Returns:
        ReactionLibrary with scored reactions at all temperatures
    """
    # Start with existing library or create new one
    if existing_lib is not None:
        lib = existing_lib
    else:
        lib = ReactionLibrary(phases=phase_set)

    if heating_sched is not None:
        temps = heating_sched.all_temps

    # Filter to only temps we need to score
    temps_to_score = lib.get_missing_temps(temps)

    if len(temps_to_score) == 0:
        # All temps already scored, nothing to do
        return lib

    if rxns_at_temps is not None:
        rxns_at_temps = {int(t): r for t, r in rxns_at_temps.items() }

    # scorers that take an entry_set get the reactions' own entries (the library's thermal model) unless given one
    if "entry_set" in inspect.signature(scorer_class).parameters and scorer_kwargs.get("entry_set") is None:
        scorer_kwargs = {**scorer_kwargs, "entry_set": GibbsEntrySet(rxn_set.entries)}

    # scorers that take onset_entries (PGOScorer) fetch them from MP when built, and a scorer is built per
    # temperature, in the pool's workers when parallel: fetch once here, so every temperature uses the same
    # energies and the workers inherit them instead of each querying MP
    if ("onset_entries" in inspect.signature(scorer_class).parameters and phase_set is not None
            and scorer_kwargs.get("onset_entries") is None):
        from ..reactions.onset import pgo_onset_entries

        es = scorer_kwargs.get("entry_set", rxn_set.entries)
        chemsys = "-".join(sorted({el.symbol for e in es for el in e.composition.elements}))
        scorer_kwargs = {**scorer_kwargs,
                         "onset_entries": pgo_onset_entries(chemsys, tuple(sorted(phase_set.phases)))}

    if parallel:
        global _scoring_globals

        _scoring_globals['score_class'] = scorer_class
        _scoring_globals['phase_set'] = phase_set
        _scoring_globals['base_rxns'] = rxn_set
        _scoring_globals['scorer_kwargs'] = scorer_kwargs
        _scoring_globals['rxns_at_tmps'] = rxns_at_temps  # None clears an earlier call's

        with mp.get_context('fork').Pool(mp.cpu_count()) as pool:
            results = pool.map(fn, temps_to_score)
            for t, r in zip(temps_to_score, results):
                lib.add_rxns_at_temp(r, t)
    else:
        if rxns_at_temps is None:
            rxns_at_temps = rxn_set.compute_at_temperatures(temps_to_score)

        for t in temps_to_score:
            scorer = scorer_class(temp=t, phase_set=phase_set, **scorer_kwargs)
            rset = rxns_at_temps.get(t)

            scored_rxns: List[ScoredReaction] = score_rxns(rset, scorer, phase_set=phase_set)
            scored_rset = ScoredReactionSet(scored_rxns, lib.phases)
            lib.add_rxns_at_temp(scored_rset, t)

    return lib