# Figure 8 — Block-level statistical diagnostic

22 block sizes × two controls × 4,000 iid simulated blocks = 176,000 blocks; seed 2026121208. Within-block observable intervals have 99% joint coverage under the iid model; plotted pointwise 95% Clopper–Pearson intervals and simultaneous one-sided 95% lower bounds across 44 configurations are distinct. Thresholds are first tested sizes meeting the criterion, not continuous minima. Not a composable finite-key proof.

## Reproduction

Run from this directory with Python dependencies installed from `requirements.txt` and a TeX distribution containing TikZ, PGFPlots, standalone and Latin Modern.

```sh
python calculate_08_statistics.py
pdflatex -interaction=nonstopmode -halt-on-error fig_statistics.tex
```

The `reference/` directory contains archived numerical benchmarks; keep it for regression checks. `data/` contains the figure inputs and numerical audit files. The supplied PDF is the manuscript figure and the PNG is its preview. 

The Jupyter notebook invokes the same numerical source files as the command-line workflow. Its working directory is the figure directory or repository root. The complete directory, including reference inputs, is required. Colab execution has not been verified.
