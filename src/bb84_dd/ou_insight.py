from typing import Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np

from .config import DEFAULT_CONFIG, SimConfig
from .dd import DD_CONDITIONS
from .ou import (
    PAPER_CHI_FREE,
    OUNoise,
    analytic_qber,
    calibrated_noise,
    chi_ou,
    filter_function,
    n_pi_pulses,
    ou_spectrum,
    pz_from_chi,
    segment_edges,
)
from .plots import DD_STYLE, PathLike, _save
from .protocol import secret_key_rate

N_COLORS = {1: "#1f77b4", 2: "#2ca02c", 4: "#d62728", 8: "#9467bd", 16: "#8c564b", 32: "#e377c2"}


def fig_toggling(tau_us: float = 10.0, path: Optional[PathLike] = None):

    fig, axes = plt.subplots(4, 1, figsize=(9, 7.2), sharex=True)
    for ax, cond in zip(axes, DD_CONDITIONS):
        n = n_pi_pulses(cond)
        e = segment_edges(tau_us, n)
        st = DD_STYLE[cond.name]
        for i, (a, b) in enumerate(zip(e[:-1], e[1:])):
            s = (-1) ** i
            ax.fill_between([a, b], 0, s, color=st["color"], alpha=0.18 if s > 0 else 0.30, step="pre")
            ax.plot([a, b], [s, s], color=st["color"], linewidth=2.4)
            if i < len(e) - 2:
                ax.plot([b, b], [s, -s], color=st["color"], linewidth=1.2, linestyle=":")
            ax.text((a + b) / 2, 0.5 * s, rf"$I_{i+1}$" + "\n" + rf"$s_{i+1}={'+' if s > 0 else '-'}1$",
                    ha="center", va="center", fontsize=9)
        for tp in e[1:-1]:
            ax.annotate("", xy=(tp, 1.35), xytext=(tp, 1.75), arrowprops=dict(arrowstyle="->", color="black"))
            ax.text(tp, 1.8, r"$\pi$", ha="center", va="bottom", fontsize=10)
        ax.axhline(0, color="gray", linewidth=0.6)
        ax.set_ylim(-1.5, 2.25)
        ax.set_yticks([-1, 0, 1])
        ax.set_ylabel(r"$y_m(t)$", fontsize=11)
        ax.set_title(f"{cond.name}: $N_\\pi$ = {n}, M = {n + 1} segment(s)", fontsize=10, loc="left")
    axes[-1].set_xlabel(r"time in the memory $t$ [$\mu$s]   ($\tau$ = %g $\mu$s)" % tau_us, fontsize=11)
    axes[-1].set_xticks(np.linspace(0, tau_us, 9))
    axes[-1].set_xticklabels(["0", r"$\tau/8$", r"$\tau/4$", r"$3\tau/8$", r"$\tau/2$", r"$5\tau/8$",
                              r"$3\tau/4$", r"$7\tau/8$", r"$\tau$"])
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_filter(tau_us: float = 10.0, tau_c_ratios: Sequence[float] = (0.1, 1.0, 10.0),
               path: Optional[PathLike] = None):

    w = np.logspace(-2.5, 2.5, 3000) / tau_us
    fig, ax = plt.subplots(figsize=(9, 5.2))
    for cond in DD_CONDITIONS:
        n = n_pi_pulses(cond)
        ax.plot(w * tau_us, filter_function(w, tau_us, n) / tau_us**2, color=DD_STYLE[cond.name]["color"],
                linewidth=2, label=f"filter $F_m(\\omega)/\\tau^2$: {cond.name}")
    ax2 = ax.twinx()
    greys = ["0.75", "0.5", "0.2"]
    for g, r in zip(greys, tau_c_ratios):
        nz = OUNoise(r * tau_us, 1.0)
        S = ou_spectrum(w, nz)
        ax2.plot(w * tau_us, S / S[0], color=g, linestyle="--", linewidth=1.6,
                 label=rf"noise $S(\omega)/S(0)$, $\tau_c/\tau={r:g}$")
    for a in (ax, ax2):
        a.set_xscale("log")
        a.set_yscale("log")
    ax.set_ylim(1e-6, 2)
    ax2.set_ylim(1e-6, 2)
    ax.set_xlabel(r"angular frequency $\omega\tau$ (dimensionless)", fontsize=11)
    ax.set_ylabel(r"filter function $F_m(\omega)/\tau^2$", fontsize=11)
    ax2.set_ylabel(r"normalized OU spectrum $S(\omega)/S(0)$", fontsize=11)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower left", framealpha=0.95)
    ax.grid(True, which="both", alpha=0.2)
    ax.set_title(r"$\chi_m = \frac{1}{2\pi}\int_0^\infty S(\omega)\,F_m(\omega)\,d\omega$: "
                 "DD pushes the filter away from low frequencies", fontsize=11)
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_design_rule(tau_us: float = 10.0, N_values: Sequence[int] = (1, 2, 4, 8, 16, 32),
                    chi_free: float = PAPER_CHI_FREE, path: Optional[PathLike] = None):

    fig, (axl, axr) = plt.subplots(1, 2, figsize=(14, 5))
    x = np.logspace(-2, 2, 200)
    for N in N_values:
        ratio = []
        for xi in x:
            tc = (tau_us / N) / xi
            nz = calibrated_noise(tau_us, tc, chi_free)
            ratio.append(chi_ou(tau_us, nz, N) / chi_free)
        axl.plot(x, ratio, color=N_COLORS[N], linewidth=2, label=f"CPMG-{N}" if N > 1 else "Hahn (N=1)")
    axl.set_xscale("log")
    axl.set_yscale("log")
    axl.axvline(1, color="gray", linestyle=":", linewidth=1)
    axl.set_xlabel(r"pulse spacing / correlation time, $\Delta/\tau_c$ with $\Delta=\tau/N$", fontsize=11)
    axl.set_ylabel(r"residual dephasing $\chi_N/\chi_{\rm free}$", fontsize=11)
    axl.set_title("DD works when the spacing is shorter than $\\tau_c$", fontsize=11)
    axl.grid(True, which="both", alpha=0.25)
    axl.legend(fontsize=9)

    cfg = DEFAULT_CONFIG
    ratios = np.logspace(-2, 1, 60)
    N_grid = np.unique(np.round(np.logspace(0, 3, 80)).astype(int))
    for L, ls in ((25, "-"), (49, "--")):
        q_free = analytic_qber(L, pz_from_chi(chi_free), cfg)
        q_floor = analytic_qber(L, 0.0, cfg)
        target = q_floor + 0.1 * (q_free - q_floor)
        needed = []
        for r in ratios:
            nz = calibrated_noise(tau_us, r * tau_us, chi_free)
            ok = [N for N in N_grid if analytic_qber(L, pz_from_chi(chi_ou(tau_us, nz, int(N))), cfg) <= target]
            needed.append(ok[0] if ok else np.nan)
        axr.plot(ratios, needed, color="black", linestyle=ls, linewidth=2, label=f"L = {L} km")
    axr.plot(ratios, 1 / ratios, color="gray", linestyle=":", linewidth=1.2, label=r"$N=\tau/\tau_c$ (spacing $=\tau_c$)")
    axr.set_xscale("log")
    axr.set_yscale("log")
    axr.set_xlabel(r"correlation time $\tau_c/\tau$", fontsize=11)
    axr.set_ylabel(r"pulses $N$ needed", fontsize=11)
    axr.set_title("CPMG pulses to reach 90 % of the achievable QBER reduction", fontsize=11)
    axr.grid(True, which="both", alpha=0.25)
    axr.legend(fontsize=9)
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_fixed_sigma(L_km: float = 49, tau_us: float = 10.0, chi_ref: float = PAPER_CHI_FREE,
                    path: Optional[PathLike] = None):

    cfg = DEFAULT_CONFIG
    sigma = calibrated_noise(tau_us, tau_us, chi_ref).sigma_rad_per_us
    ratios = np.logspace(-2.5, 2.5, 300)
    fig, ax = plt.subplots(figsize=(9, 5.2))
    for cond in DD_CONDITIONS:
        n = n_pi_pulses(cond)
        q = [analytic_qber(L_km, pz_from_chi(chi_ou(tau_us, OUNoise(r * tau_us, sigma), n)), cfg) for r in ratios]
        ax.plot(ratios, np.array(q) * 100, color=DD_STYLE[cond.name]["color"], linewidth=2.2, label=cond.name)
    ax.axhline(analytic_qber(L_km, 0.0, cfg) * 100, color="gray", linestyle=":", linewidth=1.2)
    ax.text(ratios[150], analytic_qber(L_km, 0.0, cfg) * 100 + 0.05, "fiber + detector floor ($p_Z = 0$)",
            fontsize=9, color="gray")
    ax.set_xscale("log")
    ax.set_xlabel(r"correlation time $\tau_c/\tau$", fontsize=11)
    ax.set_ylabel("QBER [%]", fontsize=11)
    ax.set_title(rf"Fixed noise amplitude $\sigma_\beta$ = {sigma:.3f} rad/$\mu$s, L = {L_km:g} km (analytic)",
                 fontsize=11)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=9)
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig_gain_map(tau_us: float = 10.0, chi_free: float = PAPER_CHI_FREE, n_pi: int = 4,
                 path: Optional[PathLike] = None):

    cfg = DEFAULT_CONFIG
    ratios = np.logspace(-2, 2, 121)
    Ls = np.linspace(1, 100, 100)
    G = np.empty((len(Ls), len(ratios)))
    r0 = np.array([secret_key_rate(analytic_qber(L, pz_from_chi(chi_free), cfg)) for L in Ls])
    for j, r in enumerate(ratios):
        pz = pz_from_chi(chi_ou(tau_us, calibrated_noise(tau_us, r * tau_us, chi_free), n_pi))
        rd = np.array([secret_key_rate(analytic_qber(L, pz, cfg)) for L in Ls])
        G[:, j] = 100 * (rd / r0 - 1)
    fig, ax = plt.subplots(figsize=(9, 5.4))
    pc = ax.pcolormesh(ratios, Ls, G, shading="auto", cmap="viridis")
    cs = ax.contour(ratios, Ls, G, levels=[10, 25, 50, 75], colors="white", linewidths=1)
    ax.clabel(cs, fmt="%d %%", fontsize=9)
    ax.set_xscale("log")
    ax.set_xlabel(r"correlation time $\tau_c/\tau$", fontsize=11)
    ax.set_ylabel("fiber length L [km]", fontsize=11)
    fig.colorbar(pc, ax=ax, label=rf"gain in $r_\infty$ with CPMG-{n_pi} vs. No DD [%]")
    ax.set_title(rf"Where DD pays off: relative increase of $r_\infty$ (analytic, $\chi_{{\rm free}}={chi_free:g}$)",
                 fontsize=11)
    fig.tight_layout()
    _save(fig, path)
    return fig
