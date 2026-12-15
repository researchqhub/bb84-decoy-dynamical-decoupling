from typing import Iterable, Optional, Sequence

import numpy as np
import pandas as pd

from .channel import depolarization_rate, survival_probability
from .config import DEFAULT_CONFIG, SimConfig
from .dd import DD_CONDITIONS, DDCondition
from .ou import PAPER_CHI_FREE, analytic_qber, calibrated_noise, chi_ou, n_pi_pulses, pz_from_chi
from .protocol import secret_key_rate, simulate_bb84
from .sweep import rep_seed

DEFAULT_TAU_C_RATIOS = tuple(np.round(np.logspace(-2, 2, 17), 6))


def ou_point(cfg: SimConfig, tau_c_us: float, cond: DDCondition, chi_free: float = PAPER_CHI_FREE):

    tau = cfg.memory_idle_time_us
    noise = calibrated_noise(tau, tau_c_us, chi_free)
    chi = chi_ou(tau, noise, n_pi_pulses(cond))
    return noise.sigma_rad_per_us, chi, pz_from_chi(chi)


def run_ou_sweep(
    cfg: SimConfig = DEFAULT_CONFIG,
    tau_c_ratios: Sequence[float] = DEFAULT_TAU_C_RATIOS,
    lengths_km: Optional[Iterable[float]] = None,
    conditions: Iterable[DDCondition] = DD_CONDITIONS,
    chi_free: float = PAPER_CHI_FREE,
    p_dark: Optional[float] = None,
    verbose: bool = True,
) -> pd.DataFrame:

    if p_dark is None:
        p_dark = cfg.dark_count_rate
    if lengths_km is None:
        lengths_km = cfg.fiber_lengths_km
    lengths_km = tuple(lengths_km)
    conditions = tuple(conditions)
    tau = cfg.memory_idle_time_us
    sqrt_k = np.sqrt(cfg.k_reps)
    records = []

    for ratio in tau_c_ratios:
        tau_c = float(ratio) * tau
        if verbose:
            print(f"  tau_c/tau = {ratio:8.3g}  (tau_c = {tau_c:.3g} us)")
        for L in lengths_km:
            p_surv = survival_probability(L, cfg.attenuation_db_per_km, cfg.detector_efficiency)
            p_depol = depolarization_rate(L, cfg.base_depol_rate, cfg.depol_ref_length_km)
            for cond in conditions:
                sigma, chi, p_z = ou_point(cfg, tau_c, cond, chi_free)
                qbers, skrs, n_sifted = [], [], []
                for k in range(cfg.k_reps):
                    res = simulate_bb84(
                        n_rounds=cfg.n_shots,
                        mu=cfg.mu,
                        p_surv_single=p_surv,
                        p_depol_channel=p_depol,
                        p_deph_memory=p_z,
                        p_dark=p_dark,
                        seed=rep_seed(cfg, int(L), cond, k),
                    )
                    qbers.append(res.qber)
                    skrs.append(res.skr)
                    n_sifted.append(res.n_sifted)
                qbers, skrs = np.asarray(qbers), np.asarray(skrs)
                q_th = analytic_qber(L, p_z, cfg, p_dark)
                records.append(
                    {
                        "tau_c_over_tau": float(ratio),
                        "tau_c_us": tau_c,
                        "L_km": L,
                        "dd": cond.name,
                        "n_pi": n_pi_pulses(cond),
                        "sigma_rad_per_us": sigma,
                        "chi": chi,
                        "p_deph": p_z,
                        "p_depol": p_depol,
                        "p_dark": p_dark,
                        "n_sifted": int(np.mean(n_sifted)),
                        "qber_mean": qbers.mean(),
                        "qber_se": qbers.std(ddof=1) / sqrt_k,
                        "skr_mean": skrs.mean(),
                        "skr_se": skrs.std(ddof=1) / sqrt_k,
                        "qber_analytic": q_th,
                        "skr_analytic": secret_key_rate(q_th),
                    }
                )
    return pd.DataFrame(records)


def ou_pz_table(
    cfg: SimConfig = DEFAULT_CONFIG,
    tau_c_ratios: Sequence[float] = DEFAULT_TAU_C_RATIOS,
    chi_free: float = PAPER_CHI_FREE,
) -> pd.DataFrame:

    rows = []
    tau = cfg.memory_idle_time_us
    for ratio in tau_c_ratios:
        for cond in DD_CONDITIONS:
            sigma, chi, p_z = ou_point(cfg, float(ratio) * tau, cond, chi_free)
            rows.append(
                {
                    "tau_c_over_tau": float(ratio),
                    "dd": cond.name,
                    "n_pi": n_pi_pulses(cond),
                    "sigma_rad_per_us": sigma,
                    "chi": chi,
                    "p_deph": p_z,
                }
            )
    return pd.DataFrame(rows)
