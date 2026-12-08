from monty.json import MSONable
from dataclasses import dataclass, field
from .heating import HeatingSchedule
from typing import Dict, List
from ..utilities.helpers import format_chem_sys
from ..reactions.scorers.core import TammanHuttigScoreErf, TammanHuttigScoreExponential, TammanHuttigScoreSoftplus, GibbsErfScore, TammanScore, TammanStrict, TammanHuttigStrict
from ..reactions.scorers.diffusion import PGOScorer, DiffusionScorer
from ..phases.solid_phase_set import process_composition_dict, process_composition_list

import json

from enum import Enum

class ScoreTypes(str, Enum):

    TAMMAN_SCORE = "TAMMAN_SCORE"
    TAMMAN_HUTTIG_SOFTPLUS_GIBBS_ERF = "TAMMAN_HUTTIG_SOFTPLUS_GIBBS_ERF"
    TAMMAN_HUTTIG_SOFTPLUS_GIBBS_SOFTPLUS = "TAMMAN_HUTTIG_SOFTPLUS_GIBBS_SOFTPLUS"
    TAMMAN_HUTTIG_EXP_GIBBS_SOFTPLUS = "TAMMAN_HUTTIG_EXP_GIBBS_SOFTPLUS"
    GIBBS_ERF_SCORE = "GIBBS_ERF_SCORE"
    PGO_SCORER = "PGO_SCORER"
    DIFFUSION_SCORER = "DIFFUSION_SCORER"
    TAMMAN_STRICT = "TAMMAN_STRICT"
    TAMMAN_HUTTIG_STRICT = "TAMMAN_HUTTIG_STRICT"


_SCORE_TYPE_MAP = {
    ScoreTypes.TAMMAN_SCORE: TammanScore,
    ScoreTypes.TAMMAN_HUTTIG_EXP_GIBBS_SOFTPLUS: TammanHuttigScoreExponential,
    ScoreTypes.TAMMAN_HUTTIG_SOFTPLUS_GIBBS_ERF: TammanHuttigScoreErf,
    ScoreTypes.TAMMAN_HUTTIG_SOFTPLUS_GIBBS_SOFTPLUS: TammanHuttigScoreSoftplus,
    ScoreTypes.GIBBS_ERF_SCORE: GibbsErfScore,
    ScoreTypes.PGO_SCORER: PGOScorer,
    ScoreTypes.DIFFUSION_SCORER: DiffusionScorer,
    ScoreTypes.TAMMAN_STRICT: TammanStrict,
    ScoreTypes.TAMMAN_HUTTIG_STRICT: TammanHuttigStrict,
}


@dataclass
class ReactionRecipe(MSONable):

    heating_schedule: HeatingSchedule
    reactant_amounts: Dict[str, float]
    simulation_size: int = 15
    num_realizations: int = 3
    exclude_phases: List[str] = field(default_factory=list)
    exclude_theoretical: bool = True
    exclude_pure_elements: bool = False
    score_type: str = ScoreTypes.TAMMAN_SCORE
    additional_gas_phases: List[str] = field(default_factory=list)
    exact_phase_set: List[str] = None
    atmospheric_phases: List[str] = field(default_factory=list)
    packing_fraction: float = 1.0
    name: str = None
    # Cell update scheme: "independent" (legacy per-site proceed draws) or
    # "pairwise" (stoichiometric pair-consumption, see
    # PairwiseReactionCalculator).
    update_scheme: str = "pairwise"
    
    def __post_init__(self):
        self.reactant_amounts = process_composition_dict(self.reactant_amounts)
        self.atmospheric_phases = process_composition_list(self.atmospheric_phases)
        self.additional_gas_phases = process_composition_list(self.additional_gas_phases)

    def to_file(self, fname: str):
        with open(fname, 'w+') as f:
            f.write(self.to_json())

    def get_score_class(self):
        return _SCORE_TYPE_MAP[self.score_type]

    @classmethod
    def from_file(self, fname: str):
        with open(fname, 'rb') as f:
            return self.from_dict(json.loads(f.read()))
