# Decoy-state BB84 with dynamical decoupling — figure reproduction

This repository contains the nine manuscript figures, numerical inputs, source code and regression checks. The calculations concern nominal models, asymptotic key-rate bounds and iid statistical diagnostics; they do not establish experimental performance or composable finite-key security. Figure 9 is a conditional estimator stress test, not a general attack-security proof.

## Figures

| Figure | Description | Source directory | PDF |
|---|---|---|---|
| 1 | Protocol architecture | [`fig1_setup`](results/figures/fig1_setup/) | [PDF](results/figures/fig1_setup/fig1_setup.pdf) |
| 2 | Residual memory phase error | [`fig2_phase`](results/figures/fig2_phase/) | [PDF](results/figures/fig2_phase/fig_phase.pdf) |
| 3 | Physical-to-cryptographic transfer | [`fig3_transfer`](results/figures/fig3_transfer/) | [PDF](results/figures/fig3_transfer/fig_transfer.pdf) |
| 4 | Signal-intensity optimization | [`fig4_source`](results/figures/fig4_source/) | [PDF](results/figures/fig4_source/fig_source.pdf) |
| 5 | Asymptotic key-rate bound and reach | [`fig5_rate`](results/figures/fig5_rate/) | [PDF](results/figures/fig5_rate/fig_rate.pdf) |
| 6 | Inverse phase-error budget | [`fig6_budget`](results/figures/fig6_budget/) | [PDF](results/figures/fig6_budget/fig_budget.pdf) |
| 7 | Minimum tested pulse count | [`fig7_control`](results/figures/fig7_control/) | [PDF](results/figures/fig7_control/fig_control.pdf) |
| 8 | Block-level statistical diagnostic | [`fig8_statistics`](results/figures/fig8_statistics/) | [PDF](results/figures/fig8_statistics/fig_statistics.pdf) |
| 9 | Conditional adversarial stress tests | [`fig9_eve`](results/figures/fig9_eve/) | [PDF](results/figures/fig9_eve/fig_eve_tests.pdf) |

## Requirements and execution

The numerical scripts use Python, NumPy, SciPy, pandas and mpmath. Python 3.13 is recommended (Python 3.12 is also a suitable option if the pinned packages install successfully); the root requirements file records the numerical package versions used for this repository check. A TeX distribution (TeX Live or MiKTeX) with TikZ, PGFPlots, standalone, Latin Modern and the packages imported by each figure is required for vector PDF compilation. Jupyter is optional. No Stim installation or editable Python package installation is needed for these nine figures.

From the repository root (Windows PowerShell):

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py --figure 2
```

Linux/macOS:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py --figure 2
```

Use `--all` instead of `--figure 2` to run all nine figures. Use `--compile-only` with either option to compile the supplied data without repeating the numerical calculations. Figures 5–7 perform large deterministic grid searches. The scripts overwrite generated files in `data/` but retain `reference/`. The runner compiles into a temporary directory and copies the PDF back after a successful build. The notebooks invoke the canonical Python scripts rather than embedding copies of the model, data or LaTeX sources. They can be opened from the repository root or their respective figure directories. The figure 9 notebooks compute their respective panels; the complete PDF is produced by the runner. Jupyter is an optional dependency (`python -m pip install jupyter ipykernel`). Colab execution requires the extracted repository and has not been verified.

## Data and provenance

Each figure is self-contained with its numerical source, plotting source and inputs. The `reference/` files are regression benchmarks and are intentionally retained even where their contents match `data/`. Numerical audit JSON files record model checks; they are not independent experimental measurements. The supplied manuscript PDFs and input data are preserved from the source repository snapshot. No earlier exploratory notebooks, reports or simulator modules are required by the retained figure scripts.

AI-assisted code development and editorial support were used in portions of this work. The research team is responsible for reviewing the code, results and any disclosure required by the journal.

## License

The source code is licensed under the [MIT License](LICENSE).

Original numerical data, generated figures, and documentation are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Third-party materials remain subject to their respective licenses.
