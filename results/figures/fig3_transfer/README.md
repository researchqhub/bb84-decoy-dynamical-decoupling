# Figure 3 — Physical-to-cryptographic transfer

241 correlation ratios × four controls; 36 count-level configurations × 2,000 blocks of 200 million emitted gates, seed 2026121203. `data/block_counts.npz` stores n, D, M for six matched classes; the arrays have shape (36, 2000, 6). Markers are plug-in means, bars are empirical 2.5th–97.5th percentiles across blocks, not confidence intervals on the mean or composable finite-key bounds.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_03_transfer.py
pdflatex -interaction=nonstopmode -halt-on-error fig_transfer.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. The archived reference data originate from the integrated-model V10 calculation. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
