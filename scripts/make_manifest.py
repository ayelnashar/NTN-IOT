"""Provenance manifest of the paper's results: frozen/MANIFEST.json.
Usage: PYTHONPATH=. python3 scripts/make_manifest.py RUNS_DIR"""
import glob
import json
import os
import shutil
import subprocess
import sys

D = sys.argv[1]
os.makedirs("frozen/chrono_runs", exist_ok=True)
runs = {}
for f in sorted(glob.glob(os.path.join(D, "*.jsonl")) + glob.glob(os.path.join(D, "*.json"))):
    name = os.path.basename(f)
    if name.startswith("trace_"):
        shutil.copy(f, "frozen/chrono_runs/" + name)
        runs[name] = dict(kind="per-step trace", rows=1)
        continue
    shutil.copy(f, "frozen/chrono_runs/" + name)
    if name.endswith(".jsonl"):
        rows = [json.loads(l) for l in open(f)]
        runs[name] = dict(
            rows=len(rows),
            stacks=sorted({r.get("stack") for r in rows if r.get("stack")}),
            scenarios=sorted({(r.get("kw") or {}).get("scen") or r.get("scenario") for r in rows} - {None}),
            seeds=sorted({r.get("seed") for r in rows if r.get("seed")}),
            barring=sorted({str(r.get("barring")) for r in rows}),
            overrides=sorted({json.dumps({k: v for k, v in (r.get("kw") or {}).items() if k != "scen"}, sort_keys=True)
                              for r in rows}),
            loads_km2=sorted({r.get("km2_nominal") for r in rows if r.get("km2_nominal") is not None}),
            model_version="2.0.0")
    else:
        runs[name] = dict(kind="validation output")
try:
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
except Exception:
    commit = None
man = dict(
    paper="Operator-Led 3GPP IoT-NTN Versus IoT-Only LoRaWAN Direct-to-Satellite Networks: A LEO Simulation Study (v18)",
    files={
        "frozen/results_v2.json": "Source of every number in Section V. Monte Carlo results of release 1.9.1 "
                                  "(frozen/results.json, model_version 1.9.0 or 1.9.1 per entry) with every entry "
                                  "covered by the chronological simulators replaced; replaced entries carry "
                                  "source='chronological v2.0'.",
        "frozen/results.json": "Monte Carlo results of release 1.9.1 (commit bf7285f): link budgets, coverage, time "
                               "coverage, interference, latency distributions, small-satellite and ISM stacks, "
                               "sensitivities of the Monte Carlo model, contention capacities of the MSS and IoT-only "
                               "stacks.",
        "frozen/chrono_v2.json": "Summary of the chronological runs (release 2.0.0): capacities, seed-paired ratios, "
                                 "equivalence tests, operating points, barring sensitivities, scenario-load results, "
                                 "validation. Built by scripts/chrono_summary.py from frozen/chrono_runs/.",
        "frozen/chrono_runs/": "Every chronological run, one JSON line per (stack, scenario, density, seed, policy, "
                               "overrides), written by scripts/cellsim_curve.py, scripts/lorasim_curve.py and "
                               "scripts/chrono_scenario_load.py.",
        "frozen/external_validation_v1_10.json": "Superseded by the chronological checks; kept for the record."},
    generating_commit=commit,
    runs=runs,
    checks=dict(monte_carlo="ntnsim.validate.run(): 67 checks", chronological="scripts/validate_chrono.py: 21 checks "
                "(frozen/chrono_runs/validation_chrono.json)"),
    capacity_procedure="scripts/chrono_capacity.py: first crossing of 0.9 per seed, linear interpolation on the "
                       "density grid, mean and Student-t interval over seeds, seed-paired log-ratio intervals")
json.dump(man, open("frozen/MANIFEST.json", "w"), indent=1)
print("manifest:", len(runs), "run files")
