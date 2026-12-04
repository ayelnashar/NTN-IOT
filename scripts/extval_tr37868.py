"""Reproduce TR 37.868 V11.0.0 Table 6.4.1.1.1 with the event-level random-access reference (three seeds)."""
import json, statistics as S
from ntnsim.racdes import lte_tr37868, TR37868
rows = []
for (m, n), ref in TR37868.items():
    rs = [lte_tr37868(n, m, seed=sd) for sd in (1, 2, 3)]
    rows.append(dict(model=m, n=n, **{k: S.mean(r[k] for r in rs) for k in ["collision", "success", "ntx_mean", "delay_mean"]}, ref=ref))
    print(rows[-1])
json.dump(rows, open("extval_tr37868.json", "w"), indent=1)
