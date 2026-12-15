from dataclasses import dataclass
from typing import Dict, Optional

import numpy as np

from .channel import depolarization_rate, signal_detection_probability_wcs, survival_probability
from .config import DEFAULT_CONFIG, SimConfig
from .dd import DD_CONDITIONS, DDCondition, DDSequence


PAPER_CHI_FREE = 0.1


@dataclass(frozen=True)
class OUNoise:


    tau_c_us: float
    sigma_rad_per_us: float

    def __post_init__(self):
        if self.tau_c_us <= 0:
            raise ValueError("tau_c_us must be > 0")
        if self.sigma_rad_per_us < 0:
            raise ValueError("sigma_rad_per_us must be >= 0")


def n_pi_pulses(cond: DDCondition) -> int:

    if cond.sequence == DDSequence.NONE:
        return 0
    if cond.sequence == DDSequence.HAHN_ECHO:
        return 1
    if cond.sequence == DDSequence.CPMG:
        if cond.n_pulses < 1:
            raise ValueError("CPMG requires n_pulses >= 1")
        return cond.n_pulses
    raise ValueError(f"Unknown DDSequence: {cond.sequence}")


def pulse_times(tau_us: float, n_pi: int) -> np.ndarray:

    if tau_us <= 0:
        raise ValueError("tau_us must be > 0")
    if n_pi < 0:
        raise ValueError("n_pi must be >= 0")
    return (np.arange(1, n_pi + 1) - 0.5) * tau_us / n_pi if n_pi > 0 else np.array([])


def segment_edges(tau_us: float, n_pi: int) -> np.ndarray:

    return np.r_[0.0, pulse_times(tau_us, n_pi), tau_us]


def toggling_function(t_us: np.ndarray, tau_us: float, n_pi: int) -> np.ndarray:

    t_us = np.asarray(t_us, dtype=float)
    n_flips = np.searchsorted(pulse_times(tau_us, n_pi), t_us, side="right")
    return np.where(n_flips % 2 == 0, 1.0, -1.0)


def segment_covariance(tau_us: float, tau_c_us: float, n_pi: int) -> np.ndarray:

    c = float(tau_c_us)
    edges = segment_edges(tau_us, n_pi)
    d = np.diff(edges)
    one_minus = -np.expm1(-d / c)
    M = len(d)
    J = np.empty((M, M))
    for i in range(M):

        x = d[i] / c
        if x < 1e-4:
            inner = c * (x**2 / 2 - x**3 / 6 + x**4 / 24)
        else:
            inner = d[i] + c * np.expm1(-x)
        J[i, i] = 2.0 * c * inner
        for j in range(i + 1, M):
            gap = edges[j] - edges[i + 1]
            J[i, j] = J[j, i] = c * c * one_minus[i] * one_minus[j] * np.exp(-gap / c)
    return J


def chi_ou(tau_us: float, noise: OUNoise, n_pi: int) -> float:

    J = segment_covariance(tau_us, noise.tau_c_us, n_pi)
    s = (-1.0) ** np.arange(J.shape[0])
    chi = 0.5 * noise.sigma_rad_per_us**2 * float(s @ J @ s)
    if chi < -1e-12 * max(1.0, noise.sigma_rad_per_us**2 * tau_us**2):
        raise ArithmeticError(f"negative chi {chi}: numerical failure")
    return max(chi, 0.0)


def pz_from_chi(chi: float) -> float:

    return -0.5 * np.expm1(-chi)


def pz_ou(tau_us: float, noise: OUNoise, n_pi: int) -> float:

    return pz_from_chi(chi_ou(tau_us, noise, n_pi))


def chi_free_closed(tau, noise: OUNoise):

    c, s2 = noise.tau_c_us, noise.sigma_rad_per_us**2
    return s2 * (tau * c - c * c * (1 - np.exp(-tau / c)))


def chi_hahn_closed(tau, noise: OUNoise):

    c, s2 = noise.tau_c_us, noise.sigma_rad_per_us**2
    r = tau / c
    return s2 * c * c * (r - 3 + 4 * np.exp(-r / 2) - np.exp(-r))


def chi_cpmg2_closed(tau, noise: OUNoise):

    c, s2 = noise.tau_c_us, noise.sigma_rad_per_us**2
    x = np.exp(-tau / (4 * c))
    return s2 * c * c * (tau / c - 5 + 4 * x + 4 * x**2 - 4 * x**3 + x**4)


def chi_cpmg4_closed(tau, noise: OUNoise):

    c, s2 = noise.tau_c_us, noise.sigma_rad_per_us**2
    x = np.exp(-tau / (8 * c))
    poly = -9 + 4 * x + 12 * x**2 - 4 * x**3 - 8 * x**4 + 4 * x**5 + 4 * x**6 - 4 * x**7 + x**8
    return s2 * c * c * (tau / c + poly)


def sigma_for_free_chi(tau_ref_us: float, tau_c_us: float, chi_free: float = PAPER_CHI_FREE) -> float:

    c, t = float(tau_c_us), float(tau_ref_us)
    x = t / c
    if x < 1e-4:
        denom = c * c * (x**2 / 2 - x**3 / 6 + x**4 / 24)
    else:
        denom = c * (t + c * np.expm1(-x))
    return float(np.sqrt(chi_free / denom))


def calibrated_noise(tau_us: float, tau_c_us: float, chi_free: float = PAPER_CHI_FREE) -> OUNoise:
    return OUNoise(tau_c_us, sigma_for_free_chi(tau_us, tau_c_us, chi_free))


def pz_ou_calibrated(tau_us: float, tau_c_us: float, n_pi: int, chi_free: float = PAPER_CHI_FREE) -> float:

    return pz_ou(tau_us, calibrated_noise(tau_us, tau_c_us, chi_free), n_pi)


def ou_dephasing_table(
    tau_us: float, tau_c_us: float, chi_free: float = PAPER_CHI_FREE
) -> Dict[str, float]:

    return {cond.name: pz_ou_calibrated(tau_us, tau_c_us, n_pi_pulses(cond), chi_free) for cond in DD_CONDITIONS}


def simulate_ou_coherence(
    tau_us: float,
    noise: OUNoise,
    n_pi: int,
    n_traj: int = 20_000,
    n_steps: int = 2_000,
    seed: Optional[int] = None,
) -> Dict[str, float]:

    rng = np.random.default_rng(seed)
    dt = tau_us / n_steps
    t_mid = (np.arange(n_steps) + 0.5) * dt
    y = toggling_function(t_mid, tau_us, n_pi)


    a_half = np.exp(-0.5 * dt / noise.tau_c_us)
    b_half = noise.sigma_rad_per_us * np.sqrt(1 - a_half * a_half)

    beta = rng.normal(0.0, noise.sigma_rad_per_us, size=n_traj)
    phi = np.zeros(n_traj)
    for k in range(n_steps):
        beta_mid = a_half * beta + b_half * rng.standard_normal(n_traj)
        phi += y[k] * beta_mid * dt
        beta = a_half * beta_mid + b_half * rng.standard_normal(n_traj)

    w = np.cos(phi)
    return {
        "W_mc": float(w.mean()),
        "W_se": float(w.std(ddof=1) / np.sqrt(n_traj)),
        "W_exact": float(np.exp(-chi_ou(tau_us, noise, n_pi))),
        "var_phi_mc": float(phi.var(ddof=1)),
        "var_phi_exact": float(2 * chi_ou(tau_us, noise, n_pi)),
    }


def analytic_qber(L_km: float, p_z: float, cfg: SimConfig = DEFAULT_CONFIG, p_dark: Optional[float] = None) -> float:

    if p_dark is None:
        p_dark = cfg.dark_count_rate
    p_surv = survival_probability(L_km, cfg.attenuation_db_per_km, cfg.detector_efficiency)
    p_depol = depolarization_rate(L_km, cfg.base_depol_rate, cfg.depol_ref_length_km)
    q = 2.0 * p_depol / 3.0
    e_z = q
    e_x = q + p_z * (1.0 - 2.0 * q)
    e_sig = 0.5 * (e_z + e_x)
    s = signal_detection_probability_wcs(cfg.mu, p_surv)
    d = (1.0 - s) * p_dark
    return (s * e_sig + 0.5 * d) / (s + d)


def filter_function(omega: np.ndarray, tau_us: float, n_pi: int) -> np.ndarray:

    omega = np.asarray(omega, dtype=float)
    edges = segment_edges(tau_us, n_pi)
    signs = (-1.0) ** np.arange(len(edges) - 1)
    w = np.where(omega == 0, 1e-12, omega)
    Y = np.zeros_like(w, dtype=complex)
    for s, a, b in zip(signs, edges[:-1], edges[1:]):
        Y += s * (np.exp(1j * w * b) - np.exp(1j * w * a)) / (1j * w)
    return np.abs(Y) ** 2


def ou_spectrum(omega: np.ndarray, noise: OUNoise) -> np.ndarray:

    c = noise.tau_c_us
    return 2.0 * noise.sigma_rad_per_us**2 * c / (1.0 + (np.asarray(omega) * c) ** 2)
