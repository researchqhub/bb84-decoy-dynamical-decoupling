from dataclasses import dataclass
from enum import IntEnum
from typing import Dict, Optional, Tuple

import numpy as np
import stim


class Basis(IntEnum):
    Z = 0
    X = 1


@dataclass
class BB84Result:
    n_rounds: int
    n_detected: int
    n_dark: int
    n_sifted: int
    n_errors: int
    qber: float
    skr: float

    def summary(self, L_km: float, dd_name: str) -> str:
        return (
            f"L={L_km:5.1f} km | DD={dd_name:10s} | sifted={self.n_sifted:,} | "
            f"QBER={100 * self.qber:.2f}% | r_inf={self.skr:.4f}"
        )


def binary_entropy(q: float) -> float:
    if q <= 0.0 or q >= 1.0:
        return 0.0
    return -q * np.log2(q) - (1.0 - q) * np.log2(1.0 - q)


def secret_key_rate(qber: float) -> float:
    return max(0.0, 1.0 - 2.0 * binary_entropy(qber))


def build_stim_samplers(
    p_depol: float, p_deph: float, seed: Optional[int] = None
) -> Dict[Tuple[int, int, int], stim.CompiledMeasurementSampler]:
    samplers = {}
    i = 0
    for alice_bit in (0, 1):
        for alice_basis in (0, 1):
            for bob_basis in (0, 1):
                c = stim.Circuit()
                if alice_basis == Basis.Z:
                    if alice_bit == 1:
                        c.append("X", [0])
                else:
                    if alice_bit == 1:
                        c.append("X", [0])
                    c.append("H", [0])
                if p_depol > 0:
                    c.append("DEPOLARIZE1", [0], p_depol)
                if p_deph > 0:
                    c.append("Z_ERROR", [0], p_deph)
                if bob_basis == Basis.X:
                    c.append("H", [0])
                c.append("M", [0])
                sampler_seed = None if seed is None else seed + i
                samplers[(alice_bit, alice_basis, bob_basis)] = c.compile_sampler(seed=sampler_seed)
                i += 1
    return samplers


def simulate_bb84(
    n_rounds: int,
    mu: float,
    p_surv_single: float,
    p_depol_channel: float,
    p_deph_memory: float,
    p_dark: float = 0.0,
    seed: Optional[int] = None,
) -> BB84Result:
    rng = np.random.default_rng(seed)

    alice_bits = rng.integers(0, 2, size=n_rounds)
    alice_bases = rng.integers(0, 2, size=n_rounds)
    bob_bases = rng.integers(0, 2, size=n_rounds)

    photon_counts = rng.poisson(lam=mu, size=n_rounds)

    p_sig_per_slot = 1.0 - (1.0 - p_surv_single) ** photon_counts
    signal_detected = rng.random(n_rounds) < p_sig_per_slot

    dark_clicks = rng.random(n_rounds) < p_dark if p_dark > 0 else np.zeros(n_rounds, dtype=bool)
    dark_bits = rng.integers(0, 2, size=n_rounds)


    stim_seed = int(rng.integers(0, 2**62))
    samplers = build_stim_samplers(p_depol_channel, p_deph_memory, seed=stim_seed)

    bob_measured = np.zeros(n_rounds, dtype=int)
    signal_idx = np.where(signal_detected)[0]
    if len(signal_idx) > 0:
        groups: Dict[Tuple[int, int, int], list] = {}
        for idx in signal_idx:
            key = (int(alice_bits[idx]), int(alice_bases[idx]), int(bob_bases[idx]))
            groups.setdefault(key, []).append(idx)
        for key, idxs in groups.items():
            results = samplers[key].sample(len(idxs))
            bob_measured[np.array(idxs)] = results[:, 0].astype(int)


    dark_only = dark_clicks & ~signal_detected
    bob_final = bob_measured.copy()
    bob_final[dark_only] = dark_bits[dark_only]
    any_detected = signal_detected | dark_clicks

    sifted_mask = any_detected & (alice_bases == bob_bases)
    n_sifted = int(sifted_mask.sum())
    n_detected = int(any_detected.sum())
    n_dark = int(dark_clicks.sum())

    if n_sifted == 0:
        return BB84Result(n_rounds, n_detected, n_dark, 0, 0, 0.5, 0.0)

    n_errors = int((alice_bits[sifted_mask] != bob_final[sifted_mask]).sum())
    qber = n_errors / n_sifted
    return BB84Result(n_rounds, n_detected, n_dark, n_sifted, n_errors, qber, secret_key_rate(qber))
