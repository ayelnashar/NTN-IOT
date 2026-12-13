"""Scenario-load runs of the chronological simulators for every 3GPP stack and the LR-FHSS controls, three seeds,
with the frozen stationary result beside each. Usage: PYTHONPATH=. python3 scripts/chrono_scenario_load.py OUT.jsonl"""
import json, os, sys, time
from ntnsim import cellsim as CS, lorasim as LS
R = json.load(open("frozen/results.json"))["scenario_matrix"]
SEEDS = [20261122, 20261123, 20261124]
jobs = [(st, CS, b) for st in ("OP-LB-NBIOT", "OP-LB-LTEM", "OP-MSS-NBIOT", "CTRL-NBIOT", "CTRL-SS-NBIOT")
        for b in ("ac", "none")] + [(st, LS, None) for st in ("CTRL-LRFHSS", "CTRL-SS-LRFHSS")]
only = os.environ.get("ONLY_STACKS")
if only:
    jobs = [j for j in jobs if j[0] in only.split(",")]
import os
done = set()
if os.path.exists(sys.argv[1]):
    for l in open(sys.argv[1]):
        r = json.loads(l)
        done.add((r.get("scenario"), r.get("stack"), r.get("barring"), r.get("seed")))
with open(sys.argv[1], "a") as f:
    for scen in ("utility_wells", "agri_water", "logistics", "disaster_urban"):
        for st, mod, bar in jobs:
            for sd in SEEDS:
                if (scen, st, bar, sd) in done:
                    continue
                t = time.time()
                kw = dict(barring=bar) if bar else {}
                try:
                    r = mod.run(st, scen, 1.0, seed=sd, cache_dir="/tmp/tlcache", **kw)
                    if mod is LS:
                        rc = LS.run(st, scen, 1.0, seed=sd, cache_dir="/tmp/tlcache", confirmed=True)
                        r["pdr_deadline_confirmed"] = rc["pdr_deadline_confirmed"]
                        r["causes_confirmed"] = rc["causes"]
                except Exception as e:
                    r = dict(stack=st, error=repr(e))
                r.pop("trace", None)
                fz = R.get(scen, {}).get(st, {})
                r.update(scenario=scen, barring=bar, wall_s=round(time.time() - t, 1),
                         frozen=dict(pdr_deadline=fz.get("pdr_deadline"), confirmed=fz.get("pdr_confirmed_deadline"), latency_p50_s=fz.get("latency_p50_s"),
                                     causes=fz.get("causes")))
                f.write(json.dumps(r) + "\n"); f.flush()
            CS._LIBRARY.clear(); LS._LIBRARY.clear()          # libraries are cached on disk; keep memory bounded
