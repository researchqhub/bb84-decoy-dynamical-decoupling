# BB84 | Quantum Hub Perú Research

Research on temporally correlated quantum-memory noise, dynamical decoupling, vacuum + weak decoy-state BB84 and inverse memory design. The model concerns asymptotic key-rate bounds and iid numerical diagnostics, not a finite-key security proof or an experimental implementation.

## Research reports

- [Physical Characterization](research/reports/physical_characterization.pdf)
- [Logical Characterization](research/reports/logical_characterization.pdf)
- [Integrated Model](research/reports/integrated_model.pdf)
- [Inverse Problem](research/reports/inverse_problem.pdf)
- [Figures — Analytical Relations](research/reports/figures_analytical_relations.pdf)

## Computational analysis

| Notebook | Scope |
|---|---|
| [Noise and control](notebooks/physical_characterization/noise_and_control.ipynb) | OU trajectories, pulse sequences, spectral density and filter functions |
| [Temporal noise](notebooks/physical_characterization/temporal_noise.ipynb) | Dephasing, noise calibration, basis-resolved QBER and DD scaling |
| [Decoy state](notebooks/logical_characterization/decoy_state.ipynb) | Single-photon bounds, key rate, source optimization and iid sampling |
| [Integrated model](notebooks/integrated_model/integrated_model.ipynb) | AB0–AB4, integrated analytical and stochastic analysis |
| [Joint optimization](notebooks/integrated_model/joint_optimization.ipynb) | Intensity optimization and control up to 256 pulses |
| [Integrated figures](notebooks/integrated_model/integrated_figures.ipynb) | Selected figures, phase-error budget and control feasibility |

`src/` contains the simulator modules; `scripts/` contains executable analyses; `tests/` contains numerical tests; `results/` contains figures and numerical data. Handwritten proofs and the manuscript are maintained separately in `research/mathematical_proofs/handwritten/` and `manuscript/`.

## Installation

```bash
python -m pip install -r requirements.txt
python -m pip install -e .
python scripts/audit_integration.py
python -m pytest
```