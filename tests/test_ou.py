import numpy as np
import pytest

from bb84_dd import DD_CONDITIONS, DEFAULT_CONFIG, simulate_bb84
from bb84_dd.channel import depolarization_rate, survival_probability
from bb84_dd.ou import (
    PAPER_CHI_FREE,
    OUNoise,
    analytic_qber,
    calibrated_noise,
    chi_cpmg2_closed,
    chi_cpmg4_closed,
    chi_free_closed,
    chi_hahn_closed,
    chi_ou,
    n_pi_pulses,
    pulse_times,
    pz_from_chi,
    pz_ou,
    simulate_ou_coherence,
    toggling_function,
)

TAU = 10.0
TAU_C_GRID = [0.05, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]


def test_pulse_times_match_table():
    assert np.allclose(pulse_times(TAU, 1), [TAU / 2])
    assert np.allclose(pulse_times(TAU, 2), [TAU / 4, 3 * TAU / 4])
    assert np.allclose(pulse_times(TAU, 4), [TAU / 8, 3 * TAU / 8, 5 * TAU / 8, 7 * TAU / 8])
    assert len(pulse_times(TAU, 0)) == 0


def test_paper_conditions_pulse_count():
    assert [n_pi_pulses(c) for c in DD_CONDITIONS] == [0, 1, 2, 4]


@pytest.mark.parametrize("n_pi", [1, 2, 4])
def test_symmetric_sequences_have_zero_area(n_pi):
    t = (np.arange(80_000) + 0.5) * TAU / 80_000
    assert abs(toggling_function(t, TAU, n_pi).mean()) < 1e-9


@pytest.mark.parametrize("tau_c", TAU_C_GRID)
@pytest.mark.parametrize(
    "n_pi, closed",
    [(0, chi_free_closed), (1, chi_hahn_closed), (2, chi_cpmg2_closed), (4, chi_cpmg4_closed)],
)
def test_chi_matches_closed_forms(tau_c, n_pi, closed):
    noise = OUNoise(tau_c, 0.7)
    assert chi_ou(TAU, noise, n_pi) == pytest.approx(closed(TAU, noise), rel=1e-7, abs=1e-12)


def test_dd_never_hurts_and_more_pulses_help():
    for tau_c in TAU_C_GRID:
        noise = OUNoise(tau_c, 1.0)
        chis = [chi_ou(TAU, noise, n) for n in (0, 1, 2, 4)]
        assert all(a >= b - 1e-12 for a, b in zip(chis, chis[1:]))


def test_long_correlation_limit():

    noise = OUNoise(1e5, 0.01)
    assert chi_ou(TAU, noise, 0) == pytest.approx(0.5 * 0.01**2 * TAU**2, rel=1e-3)
    assert chi_ou(TAU, noise, 1) / chi_ou(TAU, noise, 0) < 1e-3


def test_hahn_leading_order():

    tau_c, s = 1e4, 0.3
    assert chi_ou(TAU, OUNoise(tau_c, s), 1) == pytest.approx(s**2 * TAU**3 / (12 * tau_c), rel=2e-3)


@pytest.mark.parametrize("n_pi", [1, 2, 4])
def test_short_correlation_limit(n_pi):

    noise = calibrated_noise(TAU, 1e-4 * TAU)
    assert chi_ou(TAU, noise, n_pi) / chi_ou(TAU, noise, 0) == pytest.approx(1.0, abs=5e-3)


@pytest.mark.parametrize("tau_c", [1e-3, 0.1, 10.0, 1e4])
def test_calibration_fixes_free_dephasing(tau_c):
    noise = calibrated_noise(TAU, tau_c)
    assert chi_ou(TAU, noise, 0) == pytest.approx(PAPER_CHI_FREE, rel=1e-9)
    assert pz_ou(TAU, noise, 0) == pytest.approx(0.5 * (1 - np.exp(-TAU / 100.0)), rel=1e-9)


def test_reference_values_at_equal_correlation_and_storage():

    noise = calibrated_noise(TAU, TAU)
    assert chi_ou(TAU, noise, 4) == pytest.approx(0.001397, rel=1e-3)
    assert pz_ou(TAU, noise, 4) == pytest.approx(0.000698, rel=1e-3)
    assert analytic_qber(49, pz_ou(TAU, noise, 0)) == pytest.approx(0.0430, abs=5e-4)
    assert analytic_qber(49, pz_ou(TAU, noise, 4)) == pytest.approx(0.0205, abs=5e-4)


def test_pz_from_chi_bounds():
    assert pz_from_chi(0.0) == 0.0
    assert pz_from_chi(1e-12) == pytest.approx(5e-13)
    assert pz_from_chi(50.0) == pytest.approx(0.5)


@pytest.mark.parametrize("ratio, n_pi", [(0.1, 1), (0.3, 4), (1.0, 2), (3.0, 0)])
def test_trajectories_match_chi(ratio, n_pi):
    noise = calibrated_noise(TAU, ratio * TAU)
    res = simulate_ou_coherence(TAU, noise, n_pi, n_traj=40_000, n_steps=400, seed=11)
    assert abs(res["W_mc"] - res["W_exact"]) < 4 * res["W_se"] + 1e-4


def test_stim_qber_matches_analytic_qber():
    cfg = DEFAULT_CONFIG
    L = 5
    p_z = pz_ou(TAU, calibrated_noise(TAU, 0.3 * TAU), 2)
    res = simulate_bb84(
        n_rounds=1_500_000,
        mu=cfg.mu,
        p_surv_single=survival_probability(L, cfg.attenuation_db_per_km, cfg.detector_efficiency),
        p_depol_channel=depolarization_rate(L, cfg.base_depol_rate, cfg.depol_ref_length_km),
        p_deph_memory=p_z,
        p_dark=cfg.dark_count_rate,
        seed=5,
    )
    q = analytic_qber(L, p_z, cfg)
    se = np.sqrt(q * (1 - q) / res.n_sifted)
    assert abs(res.qber - q) < 4 * se


@pytest.mark.parametrize("tau_c, n_pi", [(0.3, 0), (3.0, 1), (30.0, 4)])
def test_filter_function_reproduces_chi(tau_c, n_pi):
    from bb84_dd.ou import filter_function, ou_spectrum

    noise = OUNoise(tau_c, 1.0)
    w = np.linspace(1e-6, 400, 2_000_001)
    chi_ff = np.trapezoid(ou_spectrum(w, noise) * filter_function(w, TAU, n_pi), w) / (2 * np.pi)
    assert chi_ff == pytest.approx(chi_ou(TAU, noise, n_pi), rel=2e-4)
