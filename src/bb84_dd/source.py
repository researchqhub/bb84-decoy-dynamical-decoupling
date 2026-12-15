from dataclasses import dataclass, field
from typing import Optional

import numpy as np


@dataclass
class PulseStats:
    n_pulses: int
    n_vacuum: int
    n_single: int
    n_multi: int
    photon_counts: np.ndarray = field(repr=False)

    @property
    def frac_single(self) -> float:
        return self.n_single / self.n_pulses

    @property
    def frac_multi(self) -> float:
        return self.n_multi / self.n_pulses

    def summary(self, mu: float) -> str:
        return (
            f"WCS emitter (mu={mu}, N={self.n_pulses:,})\n"
            f"  Vacuum   (n=0):  {self.n_vacuum:>8,}  ({100 * self.n_vacuum / self.n_pulses:.2f}%)\n"
            f"  Single   (n=1):  {self.n_single:>8,}  ({100 * self.frac_single:.2f}%)\n"
            f"  Multi    (n>=2): {self.n_multi:>8,}  ({100 * self.frac_multi:.2f}%)"
        )


def emit_pulses(n_pulses: int, mu: float, seed: Optional[int] = None) -> PulseStats:
    rng = np.random.default_rng(seed)
    counts = rng.poisson(lam=mu, size=n_pulses)
    return PulseStats(
        n_pulses=n_pulses,
        n_vacuum=int(np.sum(counts == 0)),
        n_single=int(np.sum(counts == 1)),
        n_multi=int(np.sum(counts >= 2)),
        photon_counts=counts,
    )
