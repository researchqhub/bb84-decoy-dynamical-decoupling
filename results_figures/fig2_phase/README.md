# Figure 2 — Residual memory phase error

Exact Gaussian OU covariance under two calibrations; 241 correlation ratios and five control sequences (2,410 plotted probabilities). Independent ODE checks use 305 integral comparisons and 610 probability comparisons. No Monte Carlo.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_02_phase.py
pdflatex -interaction=nonstopmode -halt-on-error fig_phase.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
