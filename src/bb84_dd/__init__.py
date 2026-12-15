from .channel import (
    attenuation_efficiency,
    depolarization_rate,
    qber_dark_floor_wcs,
    signal_detection_probability_wcs,
    survival_probability,
)
from .config import DEFAULT_CONFIG, SECURITY_THRESHOLD, SimConfig
from .dd import (
    DD_CONDITIONS,
    DDCondition,
    DDSequence,
    NoiseModel,
    compare_sequences,
    effective_dephasing_prob,
)
from .ou import (
    PAPER_CHI_FREE,
    OUNoise,
    analytic_qber,
    calibrated_noise,
    chi_ou,
    n_pi_pulses,
    pz_from_chi,
    pz_ou,
    pz_ou_calibrated,
    sigma_for_free_chi,
    simulate_ou_coherence,
)
from .protocol import BB84Result, Basis, binary_entropy, build_stim_samplers, secret_key_rate, simulate_bb84
from .source import PulseStats, emit_pulses
from .sweep import rep_seed, run_benchmark, run_dark_sensitivity, run_raw, run_sweep

__version__ = "1.0.0"

__all__ = [
    "attenuation_efficiency",
    "depolarization_rate",
    "qber_dark_floor_wcs",
    "signal_detection_probability_wcs",
    "survival_probability",
    "DEFAULT_CONFIG",
    "SECURITY_THRESHOLD",
    "SimConfig",
    "DD_CONDITIONS",
    "DDCondition",
    "DDSequence",
    "NoiseModel",
    "compare_sequences",
    "effective_dephasing_prob",
    "BB84Result",
    "Basis",
    "binary_entropy",
    "build_stim_samplers",
    "secret_key_rate",
    "simulate_bb84",
    "PulseStats",
    "emit_pulses",
    "rep_seed",
    "run_benchmark",
    "run_dark_sensitivity",
    "run_raw",
    "run_sweep",
    "PAPER_CHI_FREE",
    "OUNoise",
    "analytic_qber",
    "calibrated_noise",
    "chi_ou",
    "n_pi_pulses",
    "pz_from_chi",
    "pz_ou",
    "pz_ou_calibrated",
    "sigma_for_free_chi",
    "simulate_ou_coherence",
]
