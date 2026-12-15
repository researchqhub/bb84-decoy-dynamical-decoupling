"""Generate data for the PNS-inspired common-yield stress test (Figure 9a)."""
from pathlib import Path
import numpy as np,csv
from model import pns
D=Path(__file__).resolve().parent/'data'; D.mkdir(exist_ok=True)
rows=[pns(float(t)) for t in np.linspace(0,1,201)]
for row in rows:
    row.update(lambda_pct=100*row['lam'],click_mu=1e6*row['Q_mu'],click_nu=1e6*row['Q_nu'],rate_million=1e6*row['R'])
with (D/'pns.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(rows[0]);print(rows[-1])
