"""Build frozen/results_v2.json: the v1.9.1 frozen results with every entry that the chronological simulators
cover replaced by their values (scenario-load KPIs of the 3GPP stacks and the LR-FHSS controls, capacities of the
array stacks, transmit-policy matrix of the array controls, goodput of the array stacks). Each replaced entry
carries source='chronological v2.0'. Usage: PYTHONPATH=. python3 scripts/merge_results_v2.py RUNS_DIR"""
import copy
import json
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from chrono_capacity import load  # noqa: E402
from ntnsim import energy as E  # noqa: E402
from ntnsim import presets as PR  # noqa: E402
from ntnsim.engine import Case  # noqa: E402

D = sys.argv[1]
R = json.load(open("frozen/results.json"))
C = json.load(open("frozen/chrono_v2.json"))
out = copy.deepcopy(R)
SRC = "chronological v2.0"
g = PR.GLOBAL
# ---- scenario matrix
for k, v in C.get("scenario_load", {}).items():
    sc, st, bar = k.split("|")
    if bar not in ("ac", "None"):
        continue
    if st not in out["scenario_matrix"].get(sc, {}):
        continue
    e = out["scenario_matrix"][sc][st]
    case = Case(st, sc)
    msgs_day = 86400.0 / case.sc["interval_s"]
    bat, lim = E.battery_years(case.st["device"], v["energy_j"], msgs_day, g["battery_mah"], g["battery_v"],
                               calendar_years=g["calendar_life_years"])
    e.update(pdr_deadline=v["pdr"], pdr_confirmed_deadline=v["confirmed"] if v["confirmed"] is not None else e.get("pdr_confirmed_deadline"),
             energy_per_msg_j=v["energy_j"], battery_years=bat, battery_limited_by=lim, causes_fraction=v["causes"],
             latency_mean_chrono_s=v["latency_mean_s"], source=SRC, chrono_replications=v["n"],
             chrono_barring=v.get("barring"), chrono_rar_late_frac=v.get("rar_late_frac"))
# ---- capacity (utility wells)
capmap = {"OP-LB-NBIOT": ("op_nb_ac", "op_nb_ac_contention"), "OP-LB-LTEM": ("op_ltem_ac", "op_ltem_ac_contention"),
          "CTRL-NBIOT": ("nb_ac", "nb_ac_contention"), "CTRL-LRFHSS": ("lr", "lr_contention")}
for st, (ks, kc) in capmap.items():
    cu = out["capacity"]["utility_wells"].get(st)
    if cu is None or ks not in C:
        continue
    for key, name in ((ks, "service"), (kc, "contention")):
        s = C.get(key)
        if not s:
            continue
        if s["mean"] is None and s["boundary"] and s["boundary"][0][0] == "above":
            b = min(x[1] for x in s["boundary"])
            cu[name] = dict(devices_per_km2=b, devices_per_km2_ci95=None, devices_per_km2_min=b, devices_per_km2_max=b,
                            lower_bound=True, replications=len(s["boundary"]), source=SRC)
            continue
        if s["mean"] is None:
            continue
        lo, hi = s["ci95"]
        cu[name] = dict(devices_per_km2=s["mean"], devices_per_km2_ci95=(lo, hi) if s["n"] >= 5 else None,
                        devices_per_km2_min=min(s["per_seed"]), devices_per_km2_max=max(s["per_seed"]),
                        per_seed_devices_per_km2=s["per_seed"], replications=s["n"], monotone=s["monotone"],
                        boundary=s["boundary"], source=SRC)
# ---- policy matrix of the array controls
pm = out["policy_matrix"]
for row in pm:
    key = {("CTRL-NBIOT", "first_visible"): "nb_ac", ("CTRL-NBIOT", "elev_threshold"): "nb_ac_pol30",
           ("CTRL-LRFHSS", "first_visible"): "lr", ("CTRL-LRFHSS", "elev_threshold"): "lr_pol30"}.get(
        (row["stack"], row["policy"]))
    if key and key in C and C[key]["mean"] is not None:
        s = C[key]
        row.update(service_per_km2=s["mean"], service_ci95=tuple(s["ci95"]) if s["n"] >= 5 else (min(s["per_seed"]), max(s["per_seed"])),
                   replications=s["n"], source=SRC)
# ---- goodput curves of the array stacks (mean over seeds at each grid load)
for st, files, flt in (("CTRL-NBIOT", ["nb_main.jsonl"], {"barring": "ac"}), ("CTRL-LRFHSS", ["lr_curve_a.jsonl", "lr_curve_b.jsonl"], None),
                       ("OP-LB-NBIOT", ["op_nb.jsonl"], {"barring": "ac"}), ("OP-LB-LTEM", ["op_ltem.jsonl"], {"barring": "ac"})):
    fs = [os.path.join(D, f) for f in files if os.path.exists(os.path.join(D, f))]
    rows = load(fs, flt) if fs else []
    if not rows:
        continue
    case = Case(st, "utility_wells")
    bits = 8 * case.sc["payload_b"]
    by = {}
    for r in rows:
        by.setdefault(r["devices_in_cell_at_45"], []).append(r["pdr"])
    old = [x for x in out["goodput"][st] if x["devices_per_cell"] < min(by)]
    new = [dict(devices_per_cell=n, pdr=sum(p) / len(p), goodput_bps=n / case.sc["interval_s"] * sum(p) / len(p) * bits,
                source=SRC) for n, p in sorted(by.items())]
    out["goodput"][st] = old + new
out["meta"]["merged"] = dict(chrono=C.get("commit"), note="entries with source='%s' replace the v1.9.1 values" % SRC)
json.dump(out, open("frozen/results_v2.json", "w"), indent=1, default=str)
print("wrote frozen/results_v2.json")
