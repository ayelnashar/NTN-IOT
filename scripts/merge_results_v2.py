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
# ---------------------------------------------------------------- v2.1: every remaining load-dependent entry
V21 = "frozen/chrono_v21.json"
if os.path.exists(V21):
    S = json.load(open(V21))
    SRC21 = "chronological v2.1"
    CELLS = ("OP-LB-NBIOT", "OP-LB-LTEM", "OP-MSS-NBIOT", "CTRL-NBIOT", "CTRL-SS-NBIOT")
    edges = None
    from ntnsim import cellsim as CS  # noqa: E402
    edges = CS.lat_edges()
    for sc, row in out["scenario_matrix"].items():
        for st, e in row.items():
            a = S["scen"].get("%s|%s|%s" % (sc, st, "ac" if st in CELLS else "unc"))
            if not a:
                continue
            c = a if st in CELLS else S["scen"].get("%s|%s|conf" % (sc, st))
            nb = S["scen"].get("%s|%s|none" % (sc, st)) if st in CELLS else None
            case = Case(st, sc)
            msgs_day = 86400.0 / case.sc["interval_s"]
            bat, lim = E.battery_years(case.st["device"], a["energy_j"], msgs_day, g["battery_mah"], g["battery_v"],
                                       calendar_years=g["calendar_life_years"])
            cdf = []
            cum = 0.0
            for x in a["lat_hist"]:
                cum += x
                cdf.append(cum)
            e.update(pdr_deadline=a["pdr"], pdr_deadline_ci95=a["pdr_ci95"], pdr=a["pdr_any"],
                     pdr_confirmed_deadline=c["confirmed"] if c else None,
                     pdr_deadline_confirmed_mode=c["pdr"] if c else None,
                     pdr_deadline_no_barring=nb["pdr"] if nb else None,
                     energy_per_msg_j=a["energy_j"], battery_years=bat, battery_limited_by=lim,
                     causes_fraction=a["causes"], causes=a["causes"], latency_p50_s=a["latency_p50_s"],
                     latency_p95_s=a["latency_p95_s"], latency_mean_s=a["latency_mean_s"],
                     latency_cdf=dict(edges_s=edges, delivered_fraction=cdf), latencies=None, latencies_confirmed=None,
                     by_level=a.get("by_level"), acks_refused_by_duty=(c or {}).get("acks_refused_by_duty"),
                     source=SRC21, chrono_replications=a["n"])
    # sensitivity: baseline from the scenario runs, cases from the sensitivity runs
    base_of = lambda st: S["scen"]["utility_wells|%s|%s" % (st, "ac" if st in CELLS else "unc")]
    sens = {}
    for st, cases in S["sens"].items():
        b = base_of(st)
        rows = [dict(case="baseline", pdr_deadline=b["pdr"], pdr_deadline_ci95=b["pdr_ci95"], latency_p95_s=b["latency_p95_s"],
                     energy_per_msg_j=b["energy_j"], source=SRC21)]
        for k, v in cases.items():
            rows.append(dict(case=k, pdr_deadline=v["pdr"], pdr_deadline_ci95=v["pdr_ci95"], latency_p95_s=v["latency_p95_s"],
                             energy_per_msg_j=v["energy_j"], confirmed=v["confirmed"], source=SRC21))
        sens[st] = rows
    sens["OP-LB-NBIOT@disaster_urban"] = out["sensitivity"].get("OP-LB-NBIOT@disaster_urban")
    out["sensitivity_monte_carlo_v191"] = out["sensitivity"]
    out["sensitivity"] = sens
    for st, cases in S["dls"].items():
        key = st + "@utility_wells"
        b = S["scen"]["utility_wells|%s|%s" % (st, "ac" if st in CELLS else "conf")]
        rows = [dict(case="baseline", pdr_deadline=b["pdr"], pdr_confirmed_deadline=b["confirmed"], source=SRC21)]
        for k, v in cases.items():
            rows.append(dict(case=k, pdr_deadline=v["pdr"], pdr_confirmed_deadline=v["confirmed"], causes=v["causes"],
                             acks_refused_by_duty=v.get("acks_refused_by_duty"), source=SRC21))
        out["dl_sensitivity"][key] = rows
    out["lora_retransmission"] = {k: dict(uplink=v["pdr"], confirmed=v["confirmed"], tx_per_msg=v.get("tx_per_msg"),
                                          acks_refused_by_duty=v.get("acks_refused_by_duty"), source=SRC21)
                                  for k, v in S["retx"].items()}
    ph = {"%dh" % (int(float(t0)) // 3600): v for t0, v in S["phase"].items()}
    ph["12h"] = {st: S["scen"]["utility_wells|%s|%s" % (st, "ac" if st in CELLS else "unc")]["pdr"]
                 for st in ph[next(iter(ph))]}
    out["orbital_phase"] = dict(sorted(ph.items(), key=lambda kv: int(kv[0][:-1])))
    out["interference"]["ism_pdr"] = {lvl: {st: (S["sens"][st]["ISM interference %s" % lvl]["pdr"] if lvl != "low" else base_of(st)["pdr"])
                                            for st in ("IO-ISM-LRFHSS", "IO-ISM-LORA-SF12") if st in S["sens"]}
                                      for lvl in ("off", "low", "medium", "high")}
    out["interference"]["tn_coexistence_pdr"] = dict(
        dedicated={sc: S["scen"]["%s|OP-LB-NBIOT|ac" % sc]["pdr"] for sc in out["scenario_matrix"]},
        cochannel=dict({sc: v["pdr"] for sc, v in S["tn"].items()}, disaster_urban=S["scen"]["disaster_urban|OP-LB-NBIOT|ac"]["pdr"]))
    # capacity and goodput of the swept stacks (utility wells)
    for st, cap in S["capacity"].items():
        cu = out["capacity"]["utility_wells"].setdefault(st, {})
        for name in ("service", "contention"):
            s_ = cap[name]
            if s_["mean"] is None:
                b = s_["boundary"]
                below = all(x[0] == "below" for x in b) if b else False
                cu[name] = dict(devices_per_km2=0.0 if below else min(x[1] for x in b), devices_per_km2_ci95=None,
                                lower_bound=not below, zero=below, replications=len(b), source=SRC21)
            else:
                cu[name] = dict(devices_per_km2=s_["mean"], devices_per_km2_ci95=tuple(s_["ci95"]) if s_["n"] >= 3 else None,
                                devices_per_km2_min=min(s_["per_seed"]), devices_per_km2_max=max(s_["per_seed"]),
                                per_seed_devices_per_km2=s_["per_seed"], replications=s_["n"], source=SRC21)
        out["goodput"][st] = [dict(devices_per_cell=r["devices_per_cell"], pdr=r["pdr"], goodput_bps=r["goodput_bps"],
                                   contention_loss=r["contention_loss"], confirmed=r["confirmed"], source=SRC21)
                              for r in S["swp"][st]]
    # array goodput below the lowest simulated load: delivery of the scenario-load runs (queues empty there)
    for st in ("OP-LB-NBIOT", "OP-LB-LTEM", "CTRL-NBIOT", "CTRL-LRFHSS"):
        a = S["scen"]["utility_wells|%s|%s" % (st, "ac" if st in CELLS else "unc")]
        case = Case(st, "utility_wells")
        bits = 8 * case.sc["payload_b"]
        for r in out["goodput"][st]:
            if not str(r.get("source", "")).startswith("chronological"):
                r.update(pdr=a["pdr_any"], goodput_bps=r["devices_per_cell"] / case.sc["interval_s"] * a["pdr_any"] * bits,
                         contention_loss=0.0, source=SRC21 + " (scenario-load delivery)")
    out["policy_chrono_v21"] = S.get("pol")
    P_ = S.get("pol") or {}
    for row in out["policy_matrix"]:
        st, pol_ = row["stack"], row["policy"]
        if st == "CTRL-LORA-SF12":
            cap = S["capacity"].get(st) if pol_ == "first_visible" else P_.get(st)
            if cap and cap["service"]["mean"] is not None:
                s_ = cap["service"]
                row.update(service_per_km2=s_["mean"], service_ci95=tuple(s_["ci95"]), replications=s_["n"], source=SRC21)
        elif st.startswith("CTRL-SS-"):
            light = (S["swp"].get(st) or [{}])[0].get("pdr") if pol_ == "first_visible" else (P_.get(st) or {}).get("0.01")
            if light is not None:
                row.update(service_per_km2=0.0 if light < 0.9 else row.get("service_per_km2"), light_load_on_time=light, source=SRC21)
out["meta"]["merged"] = dict(chrono=C.get("commit"), chrono_v21=(json.load(open(V21)).get("commit") if os.path.exists(V21) else None),
                             note="entries with source='%s' or '%s' replace the v1.9.1 values" % (SRC, "chronological v2.1"))
json.dump(out, open("frozen/results_v2.json", "w"), indent=1, default=str)
print("wrote frozen/results_v2.json")
