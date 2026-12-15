import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from bb84_dd.ou_insight import (
    fig_design_rule,
    fig_filter,
    fig_fixed_sigma,
    fig_gain_map,
    fig_toggling,
)


def main() -> int:
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "results/physical_characterization/figures")
    out.mkdir(parents=True, exist_ok=True)
    fig_toggling(path=out / "ou_fig5_toggling.png")
    fig_filter(path=out / "ou_fig6_filter_functions.png")
    fig_design_rule(path=out / "ou_fig7_design_rule.png")
    fig_fixed_sigma(path=out / "ou_fig8_fixed_sigma.png")
    fig_gain_map(path=out / "ou_fig9_gain_map.png")
    print(f"figures in {out}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
