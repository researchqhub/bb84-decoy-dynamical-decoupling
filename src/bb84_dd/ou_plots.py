from typing import Optional, Sequence

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from .config import DEFAULT_CONFIG, SECURITY_THRESHOLD, SimConfig
from .dd import DD_CONDITIONS, NoiseModel, effective_dephasing_prob
from .ou import PAPER_CHI_FREE, calibrated_noise, n_pi_pulses, pz_ou, simulate_ou_coherence
from .plots import DD_STYLE, PathLike, _save


def _sel(df: pd.DataFrame, **kw) -> pd.DataFrame:
    mask = np.ones(len(df), dtype=bool)
    for col, val in kw.items():
        mask &= np.isclose(df[col].to_numpy(dtype=float), val) if isinstance(val, float) else df[col].to_numpy() == val
    return df[mask]


def _ratio_axis(ax):
    ax.set_xscale("log")
    ax.set_xlabel(r"Correlation time $\tau_c/\tau$", fontsize=12)
    ax.grid(True, which="both", alpha=0.25)
    ax.axvline(1.0, color="gray", linewidth=0.8, linestyle=":")


def fig_ou_pz(
    cfg: SimConfig = DEFAULT_CONFIG,
    chi_free: float = PAPER_CHI_FREE,
    path: Optional[PathLike] = None,
):

    tau = cfg.memory_idle_time_us
    ratios = np.logspace(-2.5, 2.5, 300)
    fig, ax = plt.subplots(figsize=(8.5, 5.2))

    for cond in DD_CONDITIONS:
        st = DD_STYLE[cond.name]
        pz = [pz_ou(tau, calibrated_noise(tau, r * tau, chi_free), n_pi_pulses(cond)) for r in ratios]
        ax.plot(ratios, np.array(pz) * 100, color=st["color"], linewidth=2.2, label=f"{cond.name} (OU, exact)")
        if cond.name != "No DD":
            n = max(cond.n_pulses, 1)
            p_paper = effective_dephasing_prob(tau, cfg.t2_us, cond.sequence, n, NoiseModel.QUASI_STATIC)
            ax.axhline(p_paper * 100, color=st["color"], linewidth=1.0, linestyle=":", alpha=0.8)

    p_free = 0.5 * (1 - np.exp(-chi_free))
    ax.axhline(p_free * 100, color="gray", linewidth=1.0, linestyle="--", alpha=0.7)
    ax.text(ratios[3], p_free * 100 + 0.08, "paper, Markovian (all conditions)", fontsize=9, color="gray")
    ax.text(ratios[-120], 2.44 + 0.08, r"paper, quasi-static $\tau/(2n)$ (dotted)", fontsize=9, color="gray")

    _ratio_axis(ax)
    ax.set_ylabel(r"Memory phase-flip probability $p_Z$ [%]", fontsize=12)
    ax.set_ylim(0, p_free * 100 * 1.12)
    ax.set_title(
        rf"OU memory noise, calibrated to $\chi_{{\rm free}}={chi_free:g}$ ($\tau$ = {tau:g} µs)", fontsize=11
    )
    ax.legend(loc="center left", fontsize=9, framealpha=0.9)
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_ou_vs_tauc(df: pd.DataFrame, L_km: float = 49, path: Optional[PathLike] = None):

    d = _sel(df, L_km=L_km)
    fig, (ax_q, ax_r) = plt.subplots(1, 2, figsize=(14, 5))
    for cond in DD_CONDITIONS:
        st = DD_STYLE[cond.name]
        s = d[d["dd"] == cond.name].sort_values("tau_c_over_tau")
        x = s["tau_c_over_tau"].to_numpy()
        ax_q.errorbar(x, s["qber_mean"] * 100, yerr=s["qber_se"] * 100, fmt="o", color=st["color"],
                      markersize=4, capsize=3, label=f"{cond.name} (Stim)")
        ax_q.plot(x, s["qber_analytic"] * 100, color=st["color"], linewidth=1.4, alpha=0.7)
        ax_r.errorbar(x, s["skr_mean"], yerr=s["skr_se"], fmt="o", color=st["color"],
                      markersize=4, capsize=3, label=f"{cond.name} (Stim)")
        ax_r.plot(x, s["skr_analytic"], color=st["color"], linewidth=1.4, alpha=0.7)

    _ratio_axis(ax_q)
    ax_q.set_ylabel("QBER [%]", fontsize=12)
    ax_q.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.1f%%"))
    ax_q.set_ylim(bottom=0)
    ax_q.set_title(f"QBER vs. noise correlation time, L = {L_km:g} km (lines: analytic)", fontsize=11)
    ax_q.legend(fontsize=9)

    _ratio_axis(ax_r)
    ax_r.set_ylabel(r"Secret fraction $r_\infty$ [bits/sifted bit]", fontsize=12)
    ax_r.set_ylim(0, 1)
    ax_r.set_title(rf"$r_\infty$ vs. noise correlation time, L = {L_km:g} km", fontsize=11)
    ax_r.legend(fontsize=9)
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_ou_vs_length(df: pd.DataFrame, ratios: Sequence[float], path: Optional[PathLike] = None):

    fig, axes = plt.subplots(1, len(ratios), figsize=(6 * len(ratios), 4.8), sharey=True)
    axes = np.atleast_1d(axes)
    L_max = df["L_km"].max()
    for ax, r in zip(axes, ratios):
        d = _sel(df, tau_c_over_tau=float(r))
        for cond in DD_CONDITIONS:
            st = DD_STYLE[cond.name]
            s = d[d["dd"] == cond.name].sort_values("L_km")
            ax.errorbar(s["L_km"], s["qber_mean"] * 100, yerr=s["qber_se"] * 100, color=st["color"],
                        linestyle=st["linestyle"], marker="o", markersize=3, capsize=2, linewidth=1.6,
                        label=cond.name)
        ax.axhline(SECURITY_THRESHOLD * 100, color="darkorange", linestyle="-.", linewidth=1.3)
        ax.set_title(rf"$\tau_c/\tau = {r:g}$", fontsize=12)
        ax.set_xlabel("Fiber Length [km]", fontsize=12)
        ax.set_xlim(0, L_max + 4)
        ax.grid(True, alpha=0.3)
    axes[0].set_ylabel("QBER [%]", fontsize=12)
    axes[0].set_ylim(0, 12)
    axes[0].yaxis.set_major_formatter(mticker.FormatStrFormatter("%.0f%%"))
    axes[0].legend(fontsize=9, loc="upper left")
    fig.suptitle("QBER vs. distance for three noise correlation times (OU model, ±1 SE)", fontsize=12)
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_ou_validation(
    cfg: SimConfig = DEFAULT_CONFIG,
    ratios: Sequence[float] = (0.03, 0.1, 0.3, 1, 3, 10, 30),
    chi_free: float = PAPER_CHI_FREE,
    n_traj: int = 20_000,
    n_steps: int = 800,
    seed: int = 2026,
    path: Optional[PathLike] = None,
):

    tau = cfg.memory_idle_time_us
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    rows = []
    for cond in DD_CONDITIONS:
        st = DD_STYLE[cond.name]
        n_pi = n_pi_pulses(cond)
        xs, w_mc, w_se, w_ex = [], [], [], []
        for i, r in enumerate(ratios):
            res = simulate_ou_coherence(tau, calibrated_noise(tau, r * tau, chi_free), n_pi,
                                        n_traj=n_traj, n_steps=n_steps, seed=seed + 97 * i + n_pi)
            xs.append(r)
            w_mc.append(res["W_mc"])
            w_se.append(res["W_se"])
            w_ex.append(res["W_exact"])
            rows.append({"tau_c_over_tau": r, "dd": cond.name, **res})
        fine = np.logspace(np.log10(min(ratios)) - 0.2, np.log10(max(ratios)) + 0.2, 200)
        w_line = [1 - 2 * pz_ou(tau, calibrated_noise(tau, f * tau, chi_free), n_pi) for f in fine]
        ax.plot(fine, w_line, color=st["color"], linewidth=1.6, alpha=0.8)
        ax.errorbar(xs, w_mc, yerr=w_se, fmt="o", color=st["color"], markersize=5, capsize=3,
                    label=f"{cond.name}: trajectories (points) vs exact (line)")
    _ratio_axis(ax)
    ax.set_ylabel(r"Coherence $|\mathbb{E}[e^{-i\phi}]|$", fontsize=12)
    ax.set_title(f"Independent check: {n_traj:,} OU trajectories per point", fontsize=11)
    ax.legend(fontsize=9, loc="center right")
    fig.tight_layout()
    _save(fig, path)
    return fig, pd.DataFrame(rows)
