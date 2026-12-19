# Figure 7 — Minimum tested pulse count

Strict target of 10 bits per million emitted gates. Two calibrations, 301 distance nodes × 161 correlation nodes each; tested family {0,1,2,4,8}. The two infeasibility classes distinguish no tested sequence sufficient from perfect phase coherence insufficient. Regions use boundary polygons, not additional simulations. Reference CSVs are required. No Monte Carlo.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_07_control.py
pdflatex -interaction=nonstopmode -halt-on-error fig_control.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. The archived reference data originate from the integrated-model V10 calculation. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
