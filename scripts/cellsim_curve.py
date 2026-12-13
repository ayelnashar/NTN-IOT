"""Delivery-versus-load curves of the chronological NB-IoT cell simulator.
Usage: PYTHONPATH=. python3 scripts/cellsim_curve.py OUT.jsonl STACK "km2,km2,..." "seed,seed,..." "none,ac" [json kwargs]"""
import json, sys, time
from ntnsim import presets as PR
from ntnsim import cellsim as CS
out, stack, loads, seeds, pols = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
kw = json.loads(sys.argv[6]) if len(sys.argv) > 6 else {}
scen = kw.pop("scen", "utility_wells")
with open(out, "a") as f:
    for sd in [int(x) for x in seeds.split(",")]:
        for pol in pols.split(","):
            for km2 in [float(x) for x in loads.split(",")]:
                t = time.time()
                r = CS.run(stack, scen, km2 / PR.SCENARIOS[scen]["local_density_km2"], seed=sd, barring=pol, cache_dir="/tmp/tlcache", **kw)
                r.pop("trace", None)
                r.update(km2_nominal=km2, kw=dict(kw, scen=scen), wall_s=round(time.time() - t, 1))
                f.write(json.dumps(r) + "\n"); f.flush()
        CS._LIBRARY.clear()                            # one library per seed; cached on disk
