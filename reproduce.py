"""Run the manuscript figure calculations and compile vector PDFs."""
from pathlib import Path
import argparse
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent / "results" / "figures"
FIGURES = {1: ('fig1_setup', 'fig1_setup', []), 2: ('fig2_phase', 'fig_phase', ['calculate_02_phase.py']), 3: ('fig3_transfer', 'fig_transfer', ['calculate_03_transfer.py']), 4: ('fig4_source', 'fig_source', ['calculate_04_source.py']), 5: ('fig5_rate', 'fig_rate', ['calculate_05_rates.py']), 6: ('fig6_budget', 'fig_budget', ['calculate_06_budget.py']), 7: ('fig7_control', 'fig_control', ['calculate_07_control.py']), 8: ('fig8_statistics', 'fig_statistics', ['calculate_08_statistics.py']), 9: ('fig9_eve', 'fig_eve_tests', ['calculate_pns.py', 'calculate_intercept.py', 'prepare_annotations.py', 'verify_eve.py'])}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--figure", type=int, choices=FIGURES)
    selection.add_argument("--all", action="store_true")
    parser.add_argument("--compile-only", action="store_true")
    args = parser.parse_args()
    if shutil.which("pdflatex") is None:
        parser.error("pdflatex is required; install MiKTeX or TeX Live first")
    for i in FIGURES if args.all else [args.figure]:
        folder, stem, scripts = FIGURES[i]
        cwd = ROOT / folder
        print(f"Figure {i}: {folder}", flush=True)
        if not args.compile_only:
            for script in scripts:
                subprocess.run([sys.executable, script], cwd=cwd, check=True)
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"-output-directory={tmp}", stem + ".tex"], cwd=cwd, check=True)
            shutil.copy2(Path(tmp) / (stem + ".pdf"), cwd / (stem + ".pdf"))

if __name__ == "__main__":
    main()
