from pathlib import Path
from typing import Optional, Union

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

from .config import DEFAULT_CONFIG, SECURITY_THRESHOLD, SimConfig
from .dd import DD_CONDITIONS, DDSequence, NoiseModel, effective_dephasing_prob

PathLike = Union[str, Path]

DD_STYLE = {
    "No DD": {"color": "black", "linestyle": "-"},
    "Hahn Echo": {"color": "blue", "linestyle": "--"},
    "CPMG-2": {"color": "green", "linestyle": "-."},
    "CPMG-4": {"color": "red", "linestyle": ":"},
}
DARK_REGIME_LABEL = {
    1e-7: "SNSPD",
    1e-5: "InGaAs APD, this work",
    1e-4: "commercial APD",
}


def _save(fig, path: Optional[PathLike]):
    if path is not None:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, dpi=150, bbox_inches="tight")


def _sel(df: pd.DataFrame, **kw) -> pd.DataFrame:
    mask = np.ones(len(df), dtype=bool)
    for col, val in kw.items():
        mask &= df[col].to_numpy() == val
    return df[mask].sort_values("L_km")


def _qber_axes(ax, L_max: float, ymax: float = 15.0):
    ax.axhline(
        SECURITY_THRESHOLD * 100,
        color="darkorange",
        linestyle="-.",
        linewidth=1.6,
        label=f"Security threshold ({int(SECURITY_THRESHOLD * 100)}%)",
    )
    ax.fill_between([0, L_max + 4], SECURITY_THRESHOLD * 100, 20, alpha=0.06, color="red")
    ax.set_xlabel("Fiber Length [km]", fontsize=12)
    ax.set_ylabel("QBER [%]", fontsize=12)
    ax.set_xlim(0, L_max + 4)
    ax.set_ylim(0, ymax)
    ax.grid(True, alpha=0.3)
    ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.0f%%"))


def _skr_axes(ax, L_max: float):
    ax.axhline(0, color="gray", linewidth=0.8, linestyle="--")
    ax.set_xlabel("Fiber Length [km]", fontsize=12)
    ax.set_ylabel(r"Secret fraction $r_\infty$ [bits/sifted bit]", fontsize=12)
    ax.set_xlim(0, L_max + 4)
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, alpha=0.3)


def _errorbar(ax, x, y, yerr, label, style, lw=2.0, marker="o", alpha=0.9):
    ax.errorbar(
        x,
        y,
        yerr=yerr,
        label=label,
        color=style["color"],
        linestyle=style["linestyle"],
        linewidth=lw,
        marker=marker,
        markersize=4,
        capsize=3,
        capthick=1,
        elinewidth=1.1,
        alpha=alpha,
    )


def fig1_dd_scaling(
    df: pd.DataFrame, cfg: SimConfig = DEFAULT_CONFIG, L_ref: float = 25, path: Optional[PathLike] = None
):
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(14, 5))
    tau, T2 = cfg.memory_idle_time_us, cfg.t2_us
    n_range = [1, 2, 4, 8, 16, 32]
    peff_qs = [effective_dephasing_prob(tau, T2, DDSequence.CPMG, n, NoiseModel.QUASI_STATIC) for n in n_range]
    peff_mk = [effective_dephasing_prob(tau, T2, DDSequence.CPMG, n, NoiseModel.MARKOVIAN) for n in n_range]
    p_free = effective_dephasing_prob(tau, T2)

    ax_a.plot(
        n_range,
        np.array(peff_qs) * 100,
        "o-",
        color="steelblue",
        linewidth=2,
        markersize=7,
        label="Quasi-static (residual-time model)",
    )
    ax_a.plot(
        n_range,
        np.array(peff_mk) * 100,
        "s--",
        color="tomato",
        linewidth=2,
        markersize=7,
        label="Markovian (independent increments)",
    )
    ax_a.axhline(
        p_free * 100, color="gray", linestyle=":", linewidth=1.5, label=f"Free evolution ({p_free * 100:.2f}%)"
    )
    ax_a.set_xscale("log")
    ax_a.set_xticks(n_range)
    ax_a.set_xticklabels(n_range)
    ax_a.set_xlabel("Number of CPMG π-pulses (n)", fontsize=12)
    ax_a.set_ylabel(r"Effective dephasing $p_{\rm eff}$ [%]", fontsize=12)
    ax_a.set_title(rf"$p_{{\rm eff}}$ vs. number of DD pulses ($\tau$={tau:g} µs, $T_2$={T2:g} µs)", fontsize=11)
    ax_a.legend(fontsize=10)
    ax_a.grid(True, alpha=0.3)

    lengths = sorted(df["L_km"].unique())
    L_sel = min(lengths, key=lambda x: abs(x - L_ref))
    names = [c.name for c in DD_CONDITIONS]
    x = np.arange(len(names))
    for nm, color, label, shift in (
        ("quasi_static", "steelblue", "Quasi-static", -0.2),
        ("markovian", "tomato", "Markovian", 0.2),
    ):
        vals, errs = [], []
        for name in names:
            row = _sel(df, dd=name, noise_model=nm, L_km=L_sel)
            vals.append(row["skr_mean"].iloc[0] if len(row) else 0.0)
            errs.append(row["skr_se"].iloc[0] if len(row) else 0.0)
        ax_b.bar(
            x + shift, vals, yerr=errs, width=0.38, label=label, color=color, alpha=0.8, edgecolor="white", capsize=3
        )
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(names, fontsize=10)
    ax_b.set_ylabel(r"Secret fraction $r_\infty$ [bits/sifted bit]", fontsize=12)
    ax_b.set_title(f"Secret fraction at L ≈ {L_sel} km", fontsize=11)
    ax_b.set_ylim(0, 1.0)
    ax_b.legend(fontsize=10)
    ax_b.grid(True, alpha=0.3, axis="y")

    fig.tight_layout()
    _save(fig, path)
    return fig


def fig2_quasi_static(df: pd.DataFrame, cfg: SimConfig = DEFAULT_CONFIG, path: Optional[PathLike] = None):
    qs = df[df["noise_model"] == NoiseModel.QUASI_STATIC.value]
    L_max = qs["L_km"].max()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))

    for cond in DD_CONDITIONS:
        sub = _sel(qs, dd=cond.name)
        _errorbar(ax1, sub["L_km"], sub["qber_mean"] * 100, sub["qber_se"] * 100, cond.name, DD_STYLE[cond.name])
        _errorbar(ax2, sub["L_km"], sub["skr_mean"], sub["skr_se"], cond.name, DD_STYLE[cond.name])

    floor = _sel(qs, dd="No DD")
    ax1.plot(
        floor["L_km"],
        floor["qber_dark_floor"] * 100,
        ":",
        color="dimgray",
        linewidth=1.6,
        label="Dark-count floor (Eq. 35)",
    )
    _qber_axes(ax1, L_max)
    p_dark = qs["p_dark"].iloc[0]
    ax1.set_title(
        f"QBER vs. fiber length, quasi-static model\n(p_dark = {p_dark:.0e}, mean ± SE, K = {cfg.k_reps})", fontsize=11
    )
    ax1.legend(fontsize=10, loc="upper left")

    _skr_axes(ax2, L_max)
    ax2.set_title(
        f"Asymptotic secret fraction vs. fiber length, quasi-static model\n"
        f"(Shor-Preskill, mean ± SE, K = {cfg.k_reps})",
        fontsize=11,
    )
    ax2.legend(fontsize=10)

    fig.tight_layout()
    _save(fig, path)
    return fig


def fig3_noise_benchmark(df: pd.DataFrame, cfg: SimConfig = DEFAULT_CONFIG, path: Optional[PathLike] = None):
    L_max = df["L_km"].max()
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    for ax, cond in zip(axes.flatten(), DD_CONDITIONS):
        style = DD_STYLE[cond.name]
        for nm, ls, marker, alpha, suffix in (
            ("quasi_static", "-", "o", 0.95, " (Quasi-static)"),
            ("markovian", "--", "s", 0.70, " (Markovian)"),
        ):
            sub = _sel(df, dd=cond.name, noise_model=nm)
            _errorbar(
                ax,
                sub["L_km"],
                sub["qber_mean"] * 100,
                sub["qber_se"] * 100,
                cond.name + suffix,
                {"color": style["color"], "linestyle": ls},
                marker=marker,
                alpha=alpha,
            )
        _qber_axes(ax, L_max)
        ax.set_title(f"{cond.name}: quasi-static vs Markovian", fontsize=11, fontweight="bold")
        ax.legend(fontsize=9, loc="upper left")

    p_dark = df["p_dark"].iloc[0]
    fig.suptitle(
        "QBER: quasi-static vs Markovian dephasing\n"
        f"(WCS μ={cfg.mu}, α={cfg.attenuation_db_per_km} dB/km, T₂={cfg.t2_us:g} µs, "
        f"τ={cfg.memory_idle_time_us:g} µs, p_dark={p_dark:.0e}, mean ± SE, K={cfg.k_reps})",
        fontsize=12,
        y=1.01,
    )
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig4_dark_sensitivity(df_dark: pd.DataFrame, cfg: SimConfig = DEFAULT_CONFIG, path: Optional[PathLike] = None):
    p_values = sorted(df_dark["p_dark"].unique())
    L_max = df_dark["L_km"].max()
    fig, axes = plt.subplots(1, len(p_values), figsize=(6.5 * len(p_values), 5.5), squeeze=False)

    for i, (ax, p_dark) in enumerate(zip(axes[0], p_values)):
        sub_p = df_dark[np.isclose(df_dark["p_dark"], p_dark)]
        floor = _sel(sub_p, dd="No DD")
        ax.plot(
            floor["L_km"],
            floor["qber_dark_floor"] * 100,
            ":",
            color="dimgray",
            linewidth=1.6,
            label="Dark-count floor (Eq. 35)",
        )
        for cond in DD_CONDITIONS:
            sub = _sel(sub_p, dd=cond.name)
            _errorbar(ax, sub["L_km"], sub["qber_mean"] * 100, sub["qber_se"] * 100, cond.name, DD_STYLE[cond.name])
        _qber_axes(ax, L_max, ymax=14.0)
        exp = int(round(np.log10(p_dark)))
        regime = DARK_REGIME_LABEL.get(p_dark, "")
        ax.set_title(
            rf"$p_{{\rm dark}} = 10^{{{exp}}}$" + (f" ({regime})" if regime else ""), fontsize=11, fontweight="bold"
        )
        if i == 0:
            ax.legend(fontsize=9, loc="upper left")

    fig.suptitle(
        "Dark-count sensitivity: QBER vs. fiber length, quasi-static model\n"
        f"(direct simulation, mean ± SE, K = {cfg.k_reps})",
        fontsize=12,
    )
    fig.tight_layout()
    _save(fig, path)
    return fig


def fig5_skr_benchmark(df: pd.DataFrame, cfg: SimConfig = DEFAULT_CONFIG, path: Optional[PathLike] = None):
    L_max = df["L_km"].max()
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    for ax, (nm, title) in zip(
        axes, (("quasi_static", "Quasi-static dephasing"), ("markovian", "Markovian dephasing"))
    ):
        for cond in DD_CONDITIONS:
            sub = _sel(df, dd=cond.name, noise_model=nm)
            lw = 2.5 if cond.name == "CPMG-4" else 1.8
            _errorbar(ax, sub["L_km"], sub["skr_mean"], sub["skr_se"], cond.name, DD_STYLE[cond.name], lw=lw)
        _skr_axes(ax, L_max)
        ax.set_title(title, fontsize=12, fontweight="bold")
        ax.legend(fontsize=10)
    p_dark = df["p_dark"].iloc[0]
    fig.suptitle(
        f"Asymptotic secret fraction benchmark (Shor-Preskill, p_dark={p_dark:.0e}, mean ± SE, K={cfg.k_reps})",
        fontsize=12,
    )
    fig.tight_layout()
    _save(fig, path)
    return fig
