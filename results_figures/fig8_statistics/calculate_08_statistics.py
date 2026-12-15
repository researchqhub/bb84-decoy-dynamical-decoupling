from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import xlogy
from scipy.stats import beta

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
DATA.mkdir(exist_ok=True)

DARK, FEC, W = 1e-5, 1.16, 0.20
CHI_FREE = 0.1


def h2(e):
    e = np.clip(e, 0, 1)
    return -(xlogy(e, e) + xlogy(1 - e, 1 - e)) / np.log(2)


def K(x, N):
    x = np.asarray(x, dtype=float)
    edges = np.r_[0, (np.arange(N) + .5) / N if N else [], 1]
    d = np.diff(edges)
    s = (-1.0) ** np.arange(N + 1)
    acc = np.zeros_like(x)
    for i, di in enumerate(d):
        t = di / x
        u = -np.expm1(-t)
        inner = np.where(t < 1e-4, x * (t*t/2 - t**3/6 + t**4/24 - t**5/120), di - x*u)
        acc += x * inner
        for j in range(i + 1, len(d)):
            gap = edges[j] - edges[i + 1]
            acc += s[i] * s[j] * x*x * u * (-np.expm1(-d[j]/x)) * np.exp(-gap/x)
    return np.maximum(acc, 0)


def pz(x, N, cal=True):
    amp2 = CHI_FREE / K(x, 0) if cal else CHI_FREE / K(1.0, 0)
    return -0.5 * np.expm1(-amp2 * K(x, N))


def optical(a, L, p):
    eta = 0.85 * 10 ** (-0.02 * np.asarray(L))
    q = 2 * np.minimum(0.005 * (1 + np.asarray(L) / 10), 0.5) / 3
    g = -np.expm1(-a * eta)
    Q = g + (1 - g) * DARK
    return Q, g*q + (1-g)*DARK/2, g*(q + (1 - 2*q) * p) + (1-g) * DARK / 2


def ylower(mu, nu, Qm, Qn):
    c = (nu / mu) ** 2
    return np.maximum(0, (np.exp(nu) * Qn - c * np.exp(mu) * Qm - (1 - c) * DARK) / (nu * (1 - nu/mu)))


def counts(L, p, mu, nu, N_block, K_blocks, rng):
    n = rng.multinomial(int(N_block), [.2, .2, .0375, .0375, .0125, .0125, .5], size=K_blocks)[:, :6]
    probs = [optical(a, L, p) for a in (mu, nu, 0.)]
    Q = np.repeat([u[0] for u in probs], 2)
    T = np.array([[u[1], u[2]] for u in probs]).ravel()
    D = rng.binomial(n, Q)
    M = rng.binomial(D, T / Q)
    assert np.all((M <= D) & (D <= n))
    return n, D, M


def cp(k, n, delta):
    lo = np.zeros(np.shape(k), float)
    hi = np.ones(np.shape(k), float)
    k, n = np.broadcast_arrays(k, n)
    a = k > 0
    b = k < n
    lo[a] = beta.ppf(delta, k[a], n[a] - k[a] + 1)
    hi[b] = beta.ppf(1 - delta, k[b] + 1, n[b] - k[b])
    return lo, hi


def propagate(mu, nu, QL, QU, TL, TU):
    rho = nu / mu
    y = np.maximum(0, (np.exp(nu) * QL[:, 2:4] - rho*rho*np.exp(mu) * QU[:, :2] - (1-rho*rho) * QU[:, 4:6]) / (nu * (1-rho)))
    num = np.exp(nu) * TU[:, 3] - TL[:, 5]
    e = np.divide(num, nu * y[:, 1], out=np.full_like(num, .5), where=y[:, 1] > 0)
    e = np.where((num < 0) | (y[:, 1] <= 0), .5, np.clip(e, 0, .5))
    ez = np.divide(TU[:, 0], QL[:, 0], out=np.full_like(num, .5), where=QL[:, 0] > 0)
    ez = np.clip(ez, 0, .5)
    rate = W * np.maximum(0, mu*np.exp(-mu) * y[:, 0] * (1 - h2(e)) - FEC * QU[:, 0] * h2(ez))
    return e, rate


def main():
    sizes = np.rint(np.geomspace(2e5, 5e7, 22)).astype(int)
    Kblocks = 4000
    rng = np.random.default_rng(2026121208)
    rows = []
    for npi in (0, 4):
        for Nblock in sizes:
            n, d, m = counts(49, float(pz(1, npi)), .568, .08, Nblock, Kblocks, rng)
            QL, QU = cp(d, n, .01/24)
            TL, TU = cp(m, n, .01/24)
            _, rate = propagate(.568, .08, QL, QU, TL, TU)
            k = int(np.sum(rate > 0))
            lo, hi = cp(np.array([k]), np.array([Kblocks]), .025)
            sim, _ = cp(np.array([k]), np.array([Kblocks]), .05/(2 * len(sizes)))
            rows.append([npi, Nblock, Nblock/1e6, k, k/Kblocks, lo[0], hi[0], sim[0]])
    stats = pd.DataFrame(rows, columns=['Npi','Nblock','M','positive','F','lo','hi','sim'])
    assert len(stats) == 44
    assert np.all((stats.sim <= stats.F) & (stats.lo <= stats.F) & (stats.F <= stats.hi))
    first = stats[stats.sim >= .9].groupby('Npi', as_index=False).first()
    stats.to_csv(DATA / 'selected_stats.csv', index=False)
    for npi in (0, 4):
        stats[stats.Npi == npi].to_csv(DATA / f'selected_stats_{npi}.csv', index=False)
    first.to_csv(DATA / 'selected_stats_thresholds.csv', index=False)
    checks = {
        'seed': 2026121208,
        'K_blocks': Kblocks,
        'sample_sizes': sizes.tolist(),
        'n_sizes': int(len(sizes)),
        'total_block_evaluations': int(len(sizes) * 2 * Kblocks),
        'threshold_M_million': {int(r.Npi): float(r.M) for _, r in first.iterrows()},
        'threshold_Nblock': {int(r.Npi): int(r.Nblock) for _, r in first.iterrows()},
        'reduction_fraction_CPMG4_vs_NoDD': float(1 - first[first.Npi == 4].iloc[0].Nblock / first[first.Npi == 0].iloc[0].Nblock),
    }
    (DATA / 'stats_checks.json').write_text(json.dumps(checks, indent=2))
    print(first.to_string(index=False))
    ref = ROOT / "reference" / "selected_stats.csv"
    if ref.exists():
        old = pd.read_csv(ref)
        assert np.array_equal(old[["Npi", "Nblock", "positive"]], stats[["Npi", "Nblock", "positive"]])
        assert np.allclose(old.select_dtypes("number"), stats.select_dtypes("number"), rtol=1e-12, atol=1e-14)
        print("PASS: original counts and probabilities reproduced within tolerance.")
    print("Total Monte Carlo blocks:", len(sizes)*2*Kblocks)


if __name__ == '__main__':
    main()
