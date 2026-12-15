from dataclasses import dataclass
from enum import Enum, auto
from typing import Dict, Tuple

import numpy as np


class DDSequence(Enum):
    NONE = auto()
    HAHN_ECHO = auto()
    CPMG = auto()


class NoiseModel(Enum):
    QUASI_STATIC = "quasi_static"
    MARKOVIAN = "markovian"


@dataclass(frozen=True)
class DDCondition:
    name: str
    sequence: DDSequence
    n_pulses: int
    seed_offset: int


DD_CONDITIONS: Tuple[DDCondition, ...] = (
    DDCondition("No DD", DDSequence.NONE, 0, 0),
    DDCondition("Hahn Echo", DDSequence.HAHN_ECHO, 0, 100),
    DDCondition("CPMG-2", DDSequence.CPMG, 2, 200),
    DDCondition("CPMG-4", DDSequence.CPMG, 4, 300),
)


def effective_dephasing_prob(
    tau_us: float,
    T2_us: float,
    sequence: DDSequence = DDSequence.NONE,
    n_pulses: int = 1,
    noise_model: NoiseModel = NoiseModel.QUASI_STATIC,
) -> float:
    if noise_model == NoiseModel.MARKOVIAN:
        return 0.5 * (1.0 - np.exp(-tau_us / T2_us))

    if sequence == DDSequence.NONE:
        tau_eff = tau_us
    elif sequence == DDSequence.HAHN_ECHO:
        tau_eff = tau_us / 2.0
    elif sequence == DDSequence.CPMG:
        if n_pulses < 1:
            raise ValueError("CPMG requires n_pulses >= 1")
        tau_eff = tau_us / (2.0 * n_pulses)
    else:
        raise ValueError(f"Unknown DDSequence: {sequence}")

    return 0.5 * (1.0 - np.exp(-tau_eff / T2_us))


def compare_sequences(tau_us: float, T2_us: float) -> Dict[str, Dict[str, float]]:
    table: Dict[str, Dict[str, float]] = {}
    for cond in DD_CONDITIONS:
        n = max(cond.n_pulses, 1)
        table[cond.name] = {
            nm.value: effective_dephasing_prob(tau_us, T2_us, cond.sequence, n, nm) for nm in NoiseModel
        }
    return table
