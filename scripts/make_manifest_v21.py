"""Add the release 2.1.0 entries to frozen/MANIFEST.json (the 2.0.0 entries are kept).
Usage: PYTHONPATH=. python3 scripts/make_manifest_v21.py"""
import json
import subprocess

man = json.load(open("frozen/MANIFEST.json"))
rows = [json.loads(l) for l in open("frozen/chrono_runs_v21/runs_v21.jsonl")]
try:
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
except Exception:
    commit = None
man["paper"] = ("Operator-Led 3GPP IoT-NTN Versus IoT-Only LoRaWAN Direct-to-Satellite Networks: "
                "A LEO Simulation Study (v19)")
man["files"]["frozen/results_v2.json"] = (
    "Source of every number in Section V. Monte Carlo results of release 1.9.1 (frozen/results.json) with every "
    "load-dependent entry replaced by the chronological simulators; replaced entries carry "
    "source='chronological v2.0' (array runs of release 2.0.0) or 'chronological v2.1'. The Monte Carlo "
    "sensitivities are kept as sensitivity_monte_carlo_v191.")
man["files"]["frozen/chrono_v21.json"] = (
    "Summary of the release 2.1.0 runs: scenario load of all 14 stacks in four scenarios, sensitivities, downlink "
    "cases, LoRaWAN retransmissions, orbital phase, co-channel terrestrial cases, load sweeps and capacities of the "
    "stacks without an array, transmit-policy rows. Built by scripts/chrono_summary_v21.py.")
man["files"]["frozen/chrono_runs_v21/"] = (
    "Every release 2.1.0 run (runs_v21.jsonl, one JSON line per run, written by scripts/chrono_v21_runs.py), the 36 "
    "chronological checks (validation_chrono_v21.json) and the 67 Monte Carlo checks (validate_mc_v21.txt).")
man["runs"]["chrono_runs_v21/runs_v21.jsonl"] = dict(
    rows=len(rows), groups=sorted({r["tag"].split("|")[0] for r in rows}),
    stacks=sorted({r["stack"] for r in rows}), scenarios=sorted({r["scenario"] for r in rows}),
    seeds=sorted({r["seed"] for r in rows}), model_version="2.1.0")
man["checks"] = dict(
    monte_carlo="ntnsim.validate.run(): 67 checks (frozen/chrono_runs_v21/validate_mc_v21.txt)",
    chronological="scripts/validate_chrono.py: 36 checks (frozen/chrono_runs_v21/validation_chrono_v21.json); "
                  "release 2.0.0: 21 checks (frozen/chrono_runs/validation_chrono.json)")
man["generating_commit_v2_0"] = man.get("generating_commit_v2_0", man.get("generating_commit"))
man["generating_commit"] = commit
json.dump(man, open("frozen/MANIFEST.json", "w"), indent=1)
print("manifest: v2.1 rows", len(rows), "commit", commit)
