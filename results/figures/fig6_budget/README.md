# Figure 6 — Inverse phase-error budget

Inverse calculation on the nominal optical grid. Interpolation screens candidates; Brent roots and signed evaluations determine strict feasibility. High-precision checks near the 140 km boundary are included. No Monte Carlo; not a global continuous-domain certificate.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_06_budget.py
pdflatex -interaction=nonstopmode -halt-on-error fig_budget.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. The archived reference data originate from the integrated-model V10 calculation. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
