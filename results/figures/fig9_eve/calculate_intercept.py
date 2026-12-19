"""Generate data for the effective intercept-resend perturbation (Figure 9b)."""
from pathlib import Path
import numpy as np,csv
from model import intercept,root
D=Path(__file__).resolve().parent/'data';D.mkdir(exist_ok=True)
for m in [0,4]:
    rows=[intercept(float(f),m=m) for f in sorted(set(np.linspace(0,.4,401))|{root(m),.25})]
    for row in rows:row.update(f_pct=100*row['f'],rate_million=1e6*row['R'])
    with (D/f'intercept_{m}.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('m',m,'boundary',root(m),'f=.25',intercept(.25,m=m))
