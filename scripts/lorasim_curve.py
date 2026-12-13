"""Delivery-versus-load curves of the chronological LR-FHSS cell simulator.
Usage: PYTHONPATH=. python3 scripts/lorasim_curve.py OUT.jsonl STACK "km2,..." "seed,..." [json kwargs]"""
import json, sys, time
from ntnsim import presets as PR
from ntnsim import lorasim as LS
out, stack, loads, seeds = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
kw = json.loads(sys.argv[5]) if len(sys.argv) > 5 else {}
scen = kw.pop("scen", "utility_wells")
with open(out, "a") as f:
    for sd in [int(x) for x in seeds.split(",")]:
        for km2 in [float(x) for x in loads.split(",")]:
            t = time.time()
            r = LS.run(stack, scen, km2 / PR.SCENARIOS[scen]["local_density_km2"], seed=sd, cache_dir="/tmp/tlcache", **kw)
            r.update(km2_nominal=km2, kw=dict(kw, scen=scen), wall_s=round(time.time() - t, 1))
            f.write(json.dumps(r) + "\n"); f.flush()
        LS._LIBRARY.clear()
