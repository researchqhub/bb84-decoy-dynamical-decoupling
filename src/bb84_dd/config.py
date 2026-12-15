from dataclasses import dataclass
from typing import Tuple


SECURITY_THRESHOLD = 0.11


@dataclass(frozen=True)
class SimConfig:
    mu: float = 0.1
    wavelength_nm: float = 1550.0

    fiber_lengths_km: Tuple[int, ...] = tuple(range(1, 81, 4))
    attenuation_db_per_km: float = 0.2
    detector_efficiency: float = 0.85
    base_depol_rate: float = 0.005
    depol_ref_length_km: float = 10.0

    dark_count_rate: float = 1e-5

    t2_us: float = 100.0
    memory_idle_time_us: float = 10.0

    n_shots: int = 100_000
    k_reps: int = 50
    random_seed: int = 67


DEFAULT_CONFIG = SimConfig()
