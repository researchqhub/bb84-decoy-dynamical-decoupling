import numpy as np


def attenuation_efficiency(length_km: float, alpha_db_per_km: float) -> float:
    return 10.0 ** (-alpha_db_per_km * length_km / 10.0)


def survival_probability(length_km: float, alpha_db_per_km: float, detector_efficiency: float) -> float:
    return attenuation_efficiency(length_km, alpha_db_per_km) * detector_efficiency


def depolarization_rate(length_km: float, base_rate: float = 0.005, ref_length_km: float = 10.0) -> float:
    return min(base_rate * (1.0 + length_km / ref_length_km), 0.5)


def signal_detection_probability_wcs(mu: float, p_surv_single: float) -> float:
    return 1.0 - np.exp(-mu * p_surv_single)


def qber_dark_floor_wcs(mu: float, p_surv_single: float, p_dark: float) -> float:
    p_sig = signal_detection_probability_wcs(mu, p_surv_single)
    numerator = 0.5 * (1.0 - p_sig) * p_dark
    denominator = p_sig + (1.0 - p_sig) * p_dark
    if denominator <= 0:
        return 0.0
    return numerator / denominator
