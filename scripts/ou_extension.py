import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from bb84_dd import DEFAULT_CONFIG
from bb84_dd.ou import PAPER_CHI_FREE
from bb84_dd.ou_plots import fig_ou_pz, fig_ou_validation, fig_ou_vs_length, fig_ou_vs_tauc
from bb84_dd.ou_sweep import DEFAULT_TAU_C_RATIOS, ou_pz_table, run_ou_sweep

PANEL_RATIOS = (0.1, 1.0, 10.0)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/physical_characterization", help="output directory (default: results/physical_characterization)")
    ap.add_argument("--quick", action="store_true", help="K=5 reps, N=20,000 shots, fewer points")
    ap.add_argument("--chi-free", type=float, default=PAPER_CHI_FREE,
                    help="chi of free evolution used for calibration (default 0.1 = paper)")
    ap.add_argument("--L", type=float, nargs="+", default=[25, 49],
                    help="fiber lengths [km] for the tau_c sweep (default: 25 49)")
    ap.add_argument("--no-validation", action="store_true", help="skip the OU trajectory check")
    args = ap.parse_args()

    cfg = DEFAULT_CONFIG
    ratios = DEFAULT_TAU_C_RATIOS
    n_traj = 20_000
    if args.quick:
        cfg = replace(cfg, k_reps=5, n_shots=20_000)
        ratios = ratios[::2]
        n_traj = 4_000

    out = Path(args.out)
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    tau = cfg.memory_idle_time_us
    print(f"K = {cfg.k_reps} reps, N = {cfg.n_shots:,} gates, tau = {tau:g} us, chi_free = {args.chi_free:g}")


    pz = ou_pz_table(cfg, ratios, args.chi_free)
    pz.to_csv(out / "ou_pz.csv", index=False)
    wide = pz.pivot(index="tau_c_over_tau", columns="dd", values="p_deph")[
        ["No DD", "Hahn Echo", "CPMG-2", "CPMG-4"]
    ]
    print("\nMemory p_Z [%] (analytic, OU):")
    print((wide * 100).round(3).to_string())
    fig_ou_pz(cfg, args.chi_free, path=fig_dir / "ou_fig1_pz_vs_tauc.png")

    t0 = time.time()

    print("\nSweep over tau_c at L =", args.L, "km:")
    df_tc = run_ou_sweep(cfg, ratios, lengths_km=args.L, chi_free=args.chi_free)
    df_tc.to_csv(out / "ou_sweep_tauc.csv", index=False)
    for L in args.L:
        fig_ou_vs_tauc(df_tc, L_km=L, path=fig_dir / f"ou_fig2_vs_tauc_L{int(L)}km.png")


    print("\nSweep over distance at tau_c/tau =", PANEL_RATIOS, ":")
    df_L = run_ou_sweep(cfg, PANEL_RATIOS, chi_free=args.chi_free)
    df_L.to_csv(out / "ou_sweep_length.csv", index=False)
    fig_ou_vs_length(df_L, PANEL_RATIOS, path=fig_dir / "ou_fig3_vs_length.png")
    print(f"Simulation time: {time.time() - t0:.0f} s")


    if not args.no_validation:
        print("\nOU trajectory check:")
        _, val = fig_ou_validation(cfg, chi_free=args.chi_free, n_traj=n_traj,
                                   path=fig_dir / "ou_fig4_validation.png")
        val.to_csv(out / "ou_validation.csv", index=False)
        z = (val["W_mc"] - val["W_exact"]) / val["W_se"]
        print(f"  {len(val)} points, max |MC - exact| = {abs(val['W_mc'] - val['W_exact']).max():.4f}, "
              f"max |z| = {abs(z).max():.2f}")


    print("\nSummary at L = 49 km (Stim mean ± SE | analytic):" if 49 in args.L else "")
    if 49 in args.L:
        s = df_tc[df_tc["L_km"] == 49]
        for r in (min(ratios), 1.0, max(ratios)):
            row = s[abs(s["tau_c_over_tau"] - r) < 1e-9]
            if row.empty:
                continue
            print(f"  tau_c/tau = {r:g}")
            for _, x in row.iterrows():
                print(f"    {x['dd']:<10} QBER {100 * x['qber_mean']:5.2f} ± {100 * x['qber_se']:.2f} % "
                      f"| {100 * x['qber_analytic']:5.2f} %   r_inf {x['skr_mean']:.3f}")
    print(f"\nResults in {out}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
