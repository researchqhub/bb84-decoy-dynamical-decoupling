# Figure 4 — Signal-intensity optimization

Discrete intensity optimization at 241 correlation ratios and 321 distances for four controls. The 600-candidate boundary search is checked against a 600 × 109 optical grid at 36 configurations and against 1,200 signal intensities. Coincident optima remain coincident; steps are grid artifacts, and absent positive optima are not plotted. No Monte Carlo.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_04_source.py
pdflatex -interaction=nonstopmode -halt-on-error fig_source.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. The archived reference data originate from the integrated-model V10 calculation. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
