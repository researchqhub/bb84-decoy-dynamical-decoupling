from typing import Iterable, Optional

import numpy as np
import pandas as pd

from .channel import (
    depolarization_rate,
    qber_dark_floor_wcs,
    signal_detection_probability_wcs,
    survival_probability,
)
from .config import DEFAULT_CONFIG, SimConfig
from .dd import DD_CONDITIONS, DDCondition, NoiseModel, effective_dephasing_prob
from .protocol import simulate_bb84


def rep_seed(cfg: SimConfig, L_km: int, cond: DDCondition, k: int) -> int:
    return cfg.random_seed + int(L_km) * 1000 + cond.seed_offset + k


def _point_params(cfg: SimConfig, L_km: int, cond: DDCondition, noise_model: NoiseModel):
    p_surv = survival_probability(L_km, cfg.attenuation_db_per_km, cfg.detector_efficiency)
    p_depol = depolarization_rate(L_km, cfg.base_depol_rate, cfg.depol_ref_length_km)
    p_deph = effective_dephasing_prob(
        cfg.memory_idle_time_us,
        cfg.t2_us,
        sequence=cond.sequence,
        n_pulses=cond.n_pulses,
        noise_model=noise_model,
    )
    return p_surv, p_depol, p_deph


def run_sweep(
    noise_model: NoiseModel,
    cfg: SimConfig = DEFAULT_CONFIG,
    p_dark: Optional[float] = None,
    conditions: Iterable[DDCondition] = DD_CONDITIONS,
) -> pd.DataFrame:
    if p_dark is None:
        p_dark = cfg.dark_count_rate
    conditions = tuple(conditions)
    records = []

    for L in cfg.fiber_lengths_km:
        for cond in conditions:
            p_surv, p_depol, p_deph = _point_params(cfg, L, cond, noise_model)
            qbers, skrs, n_sifteds, n_darks = [], [], [], []

            for k in range(cfg.k_reps):
                res = simulate_bb84(
                    n_rounds=cfg.n_shots,
                    mu=cfg.mu,
                    p_surv_single=p_surv,
                    p_depol_channel=p_depol,
                    p_deph_memory=p_deph,
                    p_dark=p_dark,
                    seed=rep_seed(cfg, L, cond, k),
                )
                qbers.append(res.qber)
                skrs.append(res.skr)
                n_sifteds.append(res.n_sifted)
                n_darks.append(res.n_dark)

            qbers = np.asarray(qbers)
            skrs = np.asarray(skrs)
            sqrt_k = np.sqrt(cfg.k_reps)
            records.append(
                {
                    "L_km": L,
                    "dd": cond.name,
                    "noise_model": noise_model.value,
                    "p_surv_single": p_surv,
                    "p_sig_wcs": signal_detection_probability_wcs(cfg.mu, p_surv),
                    "p_depol": p_depol,
                    "p_deph": p_deph,
                    "p_dark": p_dark,
                    "qber_dark_floor": qber_dark_floor_wcs(cfg.mu, p_surv, p_dark),
                    "n_sifted": int(np.mean(n_sifteds)),
                    "n_dark_mean": float(np.mean(n_darks)),
                    "qber_mean": qbers.mean(),
                    "qber_std": qbers.std(ddof=1),
                    "qber_se": qbers.std(ddof=1) / sqrt_k,
                    "skr_mean": skrs.mean(),
                    "skr_std": skrs.std(ddof=1),
                    "skr_se": skrs.std(ddof=1) / sqrt_k,
                }
            )

    return pd.DataFrame(records)


def run_benchmark(cfg: SimConfig = DEFAULT_CONFIG, verbose: bool = True) -> pd.DataFrame:
    frames = []
    for nm in (NoiseModel.QUASI_STATIC, NoiseModel.MARKOVIAN):
        if verbose:
            print(f"  sweep: {nm.value} (p_dark={cfg.dark_count_rate:.0e})")
        frames.append(run_sweep(nm, cfg))
    return pd.concat(frames, ignore_index=True)


def run_dark_sensitivity(
    cfg: SimConfig = DEFAULT_CONFIG,
    p_dark_values: Iterable[float] = (1e-7, 1e-5, 1e-4),
    noise_model: NoiseModel = NoiseModel.QUASI_STATIC,
    verbose: bool = True,
) -> pd.DataFrame:
    frames = []
    for p_dark in p_dark_values:
        if verbose:
            print(f"  sweep: {noise_model.value} (p_dark={p_dark:.0e})")
        frames.append(run_sweep(noise_model, cfg, p_dark=p_dark))
    return pd.concat(frames, ignore_index=True)


def run_raw(
    noise_model: NoiseModel = NoiseModel.QUASI_STATIC,
    cfg: SimConfig = DEFAULT_CONFIG,
    p_dark: Optional[float] = None,
) -> pd.DataFrame:
    if p_dark is None:
        p_dark = cfg.dark_count_rate
    records = []
    for L in cfg.fiber_lengths_km:
        for cond in DD_CONDITIONS:
            p_surv, p_depol, p_deph = _point_params(cfg, L, cond, noise_model)
            for k in range(cfg.k_reps):
                res = simulate_bb84(
                    n_rounds=cfg.n_shots,
                    mu=cfg.mu,
                    p_surv_single=p_surv,
                    p_depol_channel=p_depol,
                    p_deph_memory=p_deph,
                    p_dark=p_dark,
                    seed=rep_seed(cfg, L, cond, k),
                )
                records.append(
                    {
                        "L_km": L,
                        "dd": cond.name,
                        "noise_model": noise_model.value,
                        "rep_id": k,
                        "qber": res.qber,
                        "skr": res.skr,
                        "n_sifted": res.n_sifted,
                        "n_dark": res.n_dark,
                    }
                )
    return pd.DataFrame(records)
