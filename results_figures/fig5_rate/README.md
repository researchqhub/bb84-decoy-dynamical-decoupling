# Figure 5 — Asymptotic key-rate bound and reach

Initial and optimized intensities, with and without CPMG-4. The full grid has 65,400 optical pairs. Open circles indicate equality with the target, not strict feasibility. Rate and reach CSVs, signed rates, selected operating points and perfect-phase sensitivity are included. No Monte Carlo.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_05_rates.py
pdflatex -interaction=nonstopmode -halt-on-error fig_rate.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. The archived reference data originate from the integrated-model V10 calculation. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
