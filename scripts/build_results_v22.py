"""v2.2: build frozen/results_v22.json, the single source of every number in the paper (v20).

Steps: split frozen/chrono_runs_v22/runs_v22.jsonl into per-file run lists (same names as frozen/chrono_runs), run
chrono_summary.py on them (frozen/chrono_v22_array.json) and chrono_summary_v21.py on runs_v21x.jsonl
(frozen/chrono_v22.json), then assemble the results file with a fresh schema:
  link_level     Monte Carlo v1.9.1 quantities that do not depend on load (link budgets, path loss, coverage,
                 cell radius, time coverage, throughput versus elevation, ISM interference statistics)
  everything else  chronological v2.2, with source and model_version on every entry
No value of an earlier release is carried into a load-dependent field; the historical files (results.json,
results_v2.json) stay in frozen/ unchanged. The build fails if a load-dependent entry lacks the v2.2 source.
Usage: PYTHONPATH=. python3 scripts/build_results_v22.py"""
import json
import os
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(__file__))
from ntnsim import cellsim as CS  # noqa: E402
from ntnsim import energy as E  # noqa: E402
from ntnsim import presets as PR  # noqa: E402
from ntnsim.engine import Case, MODEL_VERSION  # noqa: E402

D = "frozen/chrono_runs_v22"
SPLIT = os.path.join(D, "split")
SRC = "chronological v2.2"
env = dict(os.environ, PYTHONPATH=".")
# ---- 1. split the v2.0-type reruns
os.makedirs(SPLIT, exist_ok=True)
files = defaultdict(list)
for line in open(os.path.join(D, "runs_v22.jsonl")):
    r = json.loads(line)
    if "error" in r:
        raise SystemExit("run error: %s %s" % (r["tag"], r["error"]))
    r["km2_nominal"] = round(r["scale"] * 0.05, 9)
    files[r["file"]].append(r)
for f, rows in files.items():
    with open(os.path.join(SPLIT, f + ".jsonl"), "w") as fh:
        for r in sorted(rows, key=lambda x: (x["stack"], str(x.get("barring")), x["scale"], x["seed"])):
            fh.write(json.dumps(r) + "\n")
print("split", {f: len(v) for f, v in sorted(files.items())})
# ---- 2. summaries
subprocess.check_call([sys.executable, "scripts/chrono_summary.py", SPLIT, "frozen/chrono_v22_array.json"], env=env)
subprocess.check_call([sys.executable, "scripts/chrono_summary_v21.py", os.path.join(D, "runs_v21x.jsonl")],
                      env=dict(env, V21_OUT="frozen/chrono_v22.json"))
C = json.load(open("frozen/chrono_v22_array.json"))
S = json.load(open("frozen/chrono_v22.json"))
R1 = json.load(open("frozen/results.json"))
g = PR.GLOBAL
CELLS = ("OP-LB-NBIOT", "OP-LB-LTEM", "OP-MSS-NBIOT", "CTRL-NBIOT", "CTRL-SS-NBIOT")
LINK_KEYS = ("link_budget", "path_loss", "coverage_curve", "cell_radius", "time_coverage", "throughput_vs_elevation",
             "ism_by_satellite")
SCEN_LINK_FIELDS = ("label", "tech", "stack", "scenario", "model", "alloc_hz", "antenna", "constellation", "coverage",
                    "device_eirp_dbm", "eirp_dbm", "f_mhz", "median_cn0_dbhz", "n0_dbm_hz", "noise_rise_db_at_45",
                    "payload", "propagation_allowances_db", "cell_area_km2_at_45", "devices_in_cell_at_45",
                    "msgs_per_s_per_beam", "dl_rf_budget")
out = dict(meta=dict(model_version=MODEL_VERSION, built_by="scripts/build_results_v22.py",
                     sources=dict(array_runs=os.path.join(SPLIT, "*.jsonl"), stack_runs=os.path.join(D, "runs_v21x.jsonl"),
                                  array_summary="frozen/chrono_v22_array.json", stack_summary="frozen/chrono_v22.json",
                                  link_level="frozen/results.json (Monte Carlo v1.9.1, load-independent quantities only)")))
try:
    out["meta"]["commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
except Exception:  # noqa: BLE001
    out["meta"]["commit"] = None
out["link_level"] = {k: R1[k] for k in LINK_KEYS if k in R1}
out["link_level"]["ism_interference"] = R1["interference"].get("ism")
out["link_level"]["tn_cochannel"] = R1["interference"].get("tn_cochannel")
out["link_level"]["source"] = "monte carlo v1.9.1 (load independent)"
# ---- scenario matrix
edges = CS.lat_edges()
STEP = 6                                     # figure CDF on every 6th edge (2400 -> 400 points)
sm = {}
for sc, row in R1["scenario_matrix"].items():
    sm[sc] = {}
    for st, e0 in row.items():
        a = S["scen"].get("%s|%s|%s" % (sc, st, "ac" if st in CELLS else "unc"))
        if not a:
            continue
        c = a if st in CELLS else S["scen"].get("%s|%s|conf" % (sc, st))
        nb = S["scen"].get("%s|%s|none" % (sc, st)) if st in CELLS else None
        case = Case(st, sc)
        bat, lim = E.battery_years(case.st["device"], a["energy_j"], 86400.0 / case.sc["interval_s"], g["battery_mah"],
                                   g["battery_v"], calendar_years=g["calendar_life_years"])
        cdf, cum = [], 0.0
        for x in a["lat_hist"]:
            cum += x
            cdf.append(cum)
        e = {k: e0[k] for k in SCEN_LINK_FIELDS if k in e0}
        e.update(pdr_deadline=a["pdr"], pdr_deadline_ci95=a["pdr_ci95"], pdr=a["pdr_any"],
                 pdr_confirmed_deadline=c["confirmed"] if c else None, pdr_deadline_confirmed_mode=c["pdr"] if c else None,
                 pdr_deadline_no_barring=nb["pdr"] if nb else None,
                 energy_per_msg_j=a["energy_j"], battery_years=bat, battery_limited_by=lim, causes=a["causes"],
                 latency_p50_s=a["latency_p50_s"], latency_p95_s=a["latency_p95_s"], latency_mean_s=a["latency_mean_s"],
                 latency_cdf=dict(edges_s=edges[STEP - 1::STEP], delivered_fraction=cdf[STEP - 1::STEP]),
                 by_level=a.get("by_level"), acks_refused_by_duty=(c or {}).get("acks_refused_by_duty"),
                 replications=a["n"], source=SRC, model_version=MODEL_VERSION)
        sm[sc][st] = e
out["scenario_matrix"] = sm


# ---- capacity (utility wells and two other scenarios on the array)
def cap_entry(s, censor_zero=False):
    if s is None:
        return None
    d = dict(replications=s["n_seeds"], censored=s["n_censored"], boundary=s["boundary"], source=SRC,
             model_version=MODEL_VERSION)
    if s["n_censored"] == 0:
        d.update(devices_per_km2=s["mean"], devices_per_km2_ci95=tuple(s["ci95"]) if s["n"] >= 3 else None,
                 per_seed_devices_per_km2=s["per_seed"], monotone=s["monotone"])
    elif s["n"] == 0 and s["below"] is not None and s["above"] is None:
        d.update(devices_per_km2=None, upper_bound=s["below"], note="every replication below the lowest load")
    elif s["n"] == 0 and s["above"] is not None and s["below"] is None:
        d.update(devices_per_km2=None, lower_bound=s["above"], note="every replication above the highest load")
    else:
        d.update(devices_per_km2=None, per_seed_devices_per_km2=s["per_seed"], upper_bound=s["below"],
                 lower_bound=s["above"], note="mixed censoring: reported per replication")
    return d


cap = {}
for st, (ks, kc, kcf) in {"OP-LB-NBIOT": ("op_nb_ac", "op_nb_ac_contention", "op_nb_ac_confirmed"),
                          "OP-LB-LTEM": ("op_ltem_ac", "op_ltem_ac_contention", "op_ltem_ac_confirmed"),
                          "CTRL-NBIOT": ("nb_ac", "nb_ac_contention", "nb_ac_confirmed"),
                          "CTRL-LRFHSS": ("lr", "lr_contention", "lr_conf1")}.items():
    cap[st] = dict(service=cap_entry(C.get(ks)), contention=cap_entry(C.get(kc)), confirmed=cap_entry(C.get(kcf)))
for st, cp in S["capacity"].items():
    cap[st] = dict(service=cap_entry(cp["service"]), contention=cap_entry(cp["contention"]))
out["capacity"] = dict(utility_wells=cap)
out["capacity_array_controls"] = {k: cap_entry(v) for k, v in C.items()
                                  if isinstance(v, dict) and "per_seed" in v}
out["capacity_ratios"] = C.get("ratios")
out["capacity_equivalence"] = C.get("equivalence")
out["operating_point"] = C.get("operating_point")
out["barring_sensitivity"] = C.get("barring_sensitivity")
# ---- goodput: projection of site delivery onto every device of the cell (labelled as such)
gp = {}
for st, files_, flt in (("CTRL-NBIOT", ["nb_main"], {"barring": "ac"}), ("CTRL-LRFHSS", ["lr_curve_a", "lr_curve_b"], None),
                        ("OP-LB-NBIOT", ["op_nb"], {"barring": "ac"}), ("OP-LB-LTEM", ["op_ltem"], {"barring": "ac"})):
    case = Case(st, "utility_wells")
    bits = 8 * case.sc["payload_b"]
    by = defaultdict(list)
    for f in files_:
        for r in files.get(f, []):
            if flt and any(r.get(k) != v for k, v in flt.items()):
                continue
            by[r["devices_in_cell_at_45"]].append(r["pdr"])
    gp[st] = [dict(devices_per_cell=n, pdr=sum(p) / len(p), goodput_bps=n / case.sc["interval_s"] * sum(p) / len(p) * bits,
                   basis="every device of the beam cell (array: site and cell coincide)", source=SRC)
              for n, p in sorted(by.items())]
for st in S["swp"]:
    gp[st] = [dict(devices_per_cell=r["devices_per_cell"], pdr=r["pdr"], goodput_bps=r["goodput_bps"],
                   contention_loss=r["contention_loss"], confirmed=r["confirmed"],
                   basis="projection: site delivery applied to every device of the footprint", source=SRC)
              for r in S["swp"][st]]
out["goodput"] = gp
# ---- sensitivities, downlink cases, retransmissions, phase, interference, policy
base_of = lambda st: S["scen"]["utility_wells|%s|%s" % (st, "ac" if st in CELLS else "unc")]  # noqa: E731
sens = {}
for st, cases in S["sens"].items():
    b = base_of(st)
    rows = [dict(case="baseline", pdr_deadline=b["pdr"], pdr_deadline_ci95=b["pdr_ci95"], latency_p95_s=b["latency_p95_s"],
                 energy_per_msg_j=b["energy_j"], source=SRC)]
    for k, v in cases.items():
        rows.append(dict(case=k, pdr_deadline=v["pdr"], pdr_deadline_ci95=v["pdr_ci95"], latency_p95_s=v["latency_p95_s"],
                         energy_per_msg_j=v["energy_j"], confirmed=v["confirmed"], causes=v.get("causes"), source=SRC))
    sens[st] = rows
out["sensitivity"] = sens
dls = {}
for st, cases in S["dls"].items():
    b = S["scen"]["utility_wells|%s|%s" % (st, "ac" if st in CELLS else "conf")]
    rows = [dict(case="baseline", pdr_deadline=b["pdr"], pdr_confirmed_deadline=b["confirmed"], source=SRC)]
    for k, v in cases.items():
        rows.append(dict(case=k, pdr_deadline=v["pdr"], pdr_confirmed_deadline=v["confirmed"], causes=v["causes"],
                         acks_refused_by_duty=v.get("acks_refused_by_duty"), by_level=v.get("by_level"), source=SRC))
    dls[st + "@utility_wells"] = rows
out["dl_sensitivity"] = dls
out["lora_retransmission"] = {k: dict(uplink=v["pdr"], confirmed=v["confirmed"], tx_per_msg=v.get("tx_per_msg"),
                                      acks_refused_by_duty=v.get("acks_refused_by_duty"), source=SRC)
                              for k, v in S["retx"].items()}
ph = {"%dh" % (int(float(t0)) // 3600): v for t0, v in S["phase"].items()}
ph["12h"] = {st: base_of(st)["pdr"] for st in ph[next(iter(ph))]}
out["orbital_phase"] = dict(sorted(ph.items(), key=lambda kv: int(kv[0][:-1])), source=SRC,
                            note="overlapping arrival windows: a sensitivity, not an independent ensemble")
out["interference"] = dict(
    ism_pdr={lvl: {st: (S["sens"][st]["ISM interference %s" % lvl]["pdr"] if lvl != "low" else base_of(st)["pdr"])
                   for st in ("IO-ISM-LRFHSS", "IO-ISM-LORA-SF12") if st in S["sens"]}
             for lvl in ("off", "low", "medium", "high")},
    tn_coexistence_pdr=dict(dedicated={sc: S["scen"]["%s|OP-LB-NBIOT|ac" % sc]["pdr"] for sc in sm},
                            cochannel=dict({sc: v["pdr"] for sc, v in S["tn"].items()},
                                           disaster_urban=S["scen"]["disaster_urban|OP-LB-NBIOT|ac"]["pdr"])),
    ism=R1["interference"].get("ism"), tn_cochannel=R1["interference"].get("tn_cochannel"), source=SRC)
pm = []
for (st, pol), key in {("CTRL-NBIOT", "first_visible"): "nb_ac", ("CTRL-NBIOT", "elev_threshold"): "nb_ac_pol30",
                       ("CTRL-LRFHSS", "first_visible"): "lr", ("CTRL-LRFHSS", "elev_threshold"): "lr_pol30"}.items():
    pm.append(dict(stack=st, policy=pol, service=cap_entry(C.get(key))))
P_ = S.get("pol") or {}
pm.append(dict(stack="CTRL-LORA-SF12", policy="first_visible", service=cap_entry(S["capacity"]["CTRL-LORA-SF12"]["service"])))
if "CTRL-LORA-SF12" in P_:
    pm.append(dict(stack="CTRL-LORA-SF12", policy="elev_threshold", service=cap_entry(P_["CTRL-LORA-SF12"]["service"])))
for st in ("CTRL-SS-NBIOT", "CTRL-SS-LRFHSS", "CTRL-SS-LORA-SF12"):
    pm.append(dict(stack=st, policy="first_visible", light_load_on_time=(S["swp"].get(st) or [{}])[0].get("pdr")))
    if st in P_:
        pm.append(dict(stack=st, policy="elev_threshold", light_load_on_time=P_[st].get("0.01")))
out["policy_matrix"] = pm
out["v22_sensitivity"] = {}
for f, rows in files.items():
    if not f.startswith("v22sens_"):
        continue
    from chrono_capacity import crossings, summary  # noqa: E402
    vn = f[len("v22sens_"):]
    for bar in ("ac", "none"):
        sub = [r for r in rows if r["barring"] == bar]
        if sub:
            out["v22_sensitivity"]["%s|%s" % (vn, bar)] = dict(
                service=cap_entry(summary(crossings(sub, "pdr_deadline", 0.9))),
                confirmed=cap_entry(summary(crossings(sub, "pdr_deadline_confirmed", 0.9))))


# ---- round-trip test: every load-dependent leaf carries the v2.2 source
def walk(x, path):
    if isinstance(x, dict):
        if "source" in x and x["source"] != SRC and not path.lstrip("/").startswith(("link_level", "interference")):
            raise SystemExit("non-v2.2 source at %s: %s" % (path, x["source"]))
        for k, v in x.items():
            walk(v, path + "/" + str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            walk(v, path + "[%d]" % i)


walk(out, "")
json.dump(out, open("frozen/results_v22.json", "w"), indent=1, default=str)
print("wrote frozen/results_v22.json", round(os.path.getsize("frozen/results_v22.json") / 1e6, 1), "MB")
