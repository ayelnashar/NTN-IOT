"""Collect the chronological-simulator runs into frozen/chrono_v2.json (the source of every capacity in the paper).
Usage: PYTHONPATH=. python3 scripts/chrono_summary.py RUNS_DIR OUT.json"""
import json
import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from chrono_capacity import contention_ok, crossings, load, paired_ratio, summary, tint  # noqa: E402

D = sys.argv[1]
OUT = sys.argv[2]


def F(name):
    p = os.path.join(D, name)
    return [p] if os.path.exists(p) else []


def cap(files, flt=None, key="pdr_deadline", target=0.9):
    rows = load(files, flt)
    if not rows:
        return None, None
    cr = crossings(rows, key, target)
    return summary(cr), cr


def near(files, flt, km2):
    """Rows of the grid load closest to km2 (one per seed)."""
    rows = load(files, flt)
    if not rows:
        return []
    g = min({r["devices_per_km2"] for r in rows}, key=lambda x: abs(x - km2))
    return [r for r in rows if r["devices_per_km2"] == g]


def mean(v):
    v = [x for x in v if x is not None]
    return sum(v) / len(v) if v else None


res = dict(source_dir=D)
try:
    res["commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
except Exception:
    res["commit"] = None
NB = F("nb_main.jsonl")
LR = F("lr_curve_a.jsonl") + F("lr_curve_b.jsonl")
blocks = {}
for nm, files, flt, key in [
        ("nb_ac", NB, {"barring": "ac"}, "pdr_deadline"),
        ("nb_none", NB, {"barring": "none"}, "pdr_deadline"),
        ("nb_ac_confirmed", NB, {"barring": "ac"}, "pdr_deadline_confirmed"),
        ("nb_none_confirmed", NB, {"barring": "none"}, "pdr_deadline_confirmed"),
        ("lr", LR, None, "pdr_deadline"),
        ("lr_conf1", F("lr_conf_a.jsonl"), None, "pdr_deadline_confirmed"),
        ("lr_conf3", F("lr_conf_b.jsonl"), None, "pdr_deadline_confirmed"),
        ("lr_conf8", F("lr_conf_c.jsonl"), None, "pdr_deadline_confirmed"),
        ("lr_nocapture", F("lr_nocap.jsonl"), None, "pdr_deadline"),
        ("nb_ac_pol30", F("nb_pol30.jsonl"), {"barring": "ac"}, "pdr_deadline"),
        ("nb_none_pol30", F("nb_pol30.jsonl"), {"barring": "none"}, "pdr_deadline"),
        ("lr_pol30", F("lr_pol30.jsonl"), None, "pdr_deadline"),
        ("op_nb_ac", F("op_nb.jsonl"), {"barring": "ac"}, "pdr_deadline"),
        ("op_nb_none", F("op_nb.jsonl"), {"barring": "none"}, "pdr_deadline"),
        ("op_nb_ac_confirmed", F("op_nb.jsonl"), {"barring": "ac"}, "pdr_deadline_confirmed"),
        ("op_ltem_ac", F("op_ltem.jsonl"), {"barring": "ac"}, "pdr_deadline"),
        ("op_ltem_none", F("op_ltem.jsonl"), {"barring": "none"}, "pdr_deadline"),
        ("op_ltem_ac_confirmed", F("op_ltem.jsonl"), {"barring": "ac"}, "pdr_deadline_confirmed"),
        ("agri_nb_ac", F("agri_nb.jsonl"), {"barring": "ac"}, "pdr_deadline"),
        ("agri_nb_none", F("agri_nb.jsonl"), {"barring": "none"}, "pdr_deadline"),
        ("agri_lr", F("agri_lr.jsonl"), None, "pdr_deadline"),
        ("log_nb_ac", F("log_nb.jsonl"), {"barring": "ac"}, "pdr_deadline"),
        ("log_nb_none", F("log_nb.jsonl"), {"barring": "none"}, "pdr_deadline"),
        ("log_lr", F("log_lr.jsonl"), None, "pdr_deadline"),
        ("lr_dr9", F("lr_dr9.jsonl"), None, "pdr_deadline"),
        ("nb_ac_contention", NB, {"barring": "ac"}, contention_ok),
        ("lr_contention", LR, None, contention_ok),
        ("op_nb_ac_contention", F("op_nb.jsonl"), {"barring": "ac"}, contention_ok),
        ("op_ltem_ac_contention", F("op_ltem.jsonl"), {"barring": "ac"}, contention_ok)]:
    s, cr = cap(files, flt, key)
    if s is not None:
        res[nm] = s
        blocks[nm] = cr
pairs = [("nb_ac", "lr"), ("nb_none", "lr"), ("nb_ac_confirmed", "lr_conf1"), ("nb_ac_confirmed", "lr_conf3"),
         ("nb_ac_confirmed", "lr_conf8"), ("nb_none_confirmed", "lr_conf3"), ("nb_none_confirmed", "lr_conf8"),
         ("nb_ac_pol30", "lr_pol30"), ("lr_dr9", "lr"), ("nb_none_pol30", "lr_pol30"), ("agri_nb_ac", "agri_lr"),
         ("agri_nb_none", "agri_lr"), ("log_nb_ac", "log_lr"), ("log_nb_none", "log_lr"), ("nb_ac", "nb_none"),
         ("lr", "lr_nocapture")]
res["ratios"] = {}
for a, b in pairs:
    if a in blocks and b in blocks:
        res["ratios"]["%s/%s" % (a, b)] = paired_ratio(blocks[a], blocks[b])
# equivalence (two one-sided tests at 5 %, i.e. the 90 % interval inside the margin)
for a, b in [("nb_ac", "lr"), ("nb_none", "lr")]:
    if a in blocks and b in blocks:
        seeds = sorted(set(blocks[a]) & set(blocks[b]))
        lr_ = [math.log(blocks[a][s][0] / blocks[b][s][0]) for s in seeds
               if isinstance(blocks[a][s][0], float) and isinstance(blocks[b][s][0], float)]
        if len(lr_) < 2:
            continue
        n = len(lr_); m = sum(lr_) / n
        sd = math.sqrt(sum((x - m) ** 2 for x in lr_) / (n - 1))
        t95 = {2: 6.314, 3: 2.920, 4: 2.353, 5: 2.132, 6: 2.015, 7: 1.943, 8: 1.895, 9: 1.860, 10: 1.833}[n]
        lo, hi = math.exp(m - t95 * sd / math.sqrt(n)), math.exp(m + t95 * sd / math.sqrt(n))
        res.setdefault("equivalence", {})["%s/%s" % (a, b)] = dict(
            ratio=math.exp(m), ci90=(lo, hi), margin=(1 / 1.1, 1.1),
            equivalent_within_10pct=bool(lo > 1 / 1.1 and hi < 1.1),
            different=bool(lo > 1.0 or hi < 1.0))
# operating point at capacity: causes, barring, offered rate, energy, latency
for nm, files, flt in [("nb_ac", NB, {"barring": "ac"}), ("nb_none", NB, {"barring": "none"}), ("lr", LR, None),
                       ("lr_conf3", F("lr_conf_b.jsonl"), None), ("lr_conf8", F("lr_conf_c.jsonl"), None),
                       ("lr_conf1", F("lr_conf_a.jsonl"), None), ("op_nb_ac", F("op_nb.jsonl"), {"barring": "ac"}),
                       ("op_nb_none", F("op_nb.jsonl"), {"barring": "none"}),
                       ("op_ltem_ac", F("op_ltem.jsonl"), {"barring": "ac"}),
                       ("op_ltem_none", F("op_ltem.jsonl"), {"barring": "none"})]:
    if nm not in res or res[nm]["mean"] is None:
        continue
    rows = near(files, flt, res[nm]["mean"])
    if not rows:
        continue
    op = dict(grid_km2=rows[0]["devices_per_km2"], n=len(rows),
              pdr_deadline=mean([r["pdr_deadline"] for r in rows]),
              confirmed=mean([r.get("pdr_deadline_confirmed") for r in rows]),
              causes={k: mean([r["causes"][k] for r in rows]) for k in rows[0]["causes"]},
              energy_j=mean([r["energy_per_msg_j"] for r in rows]),
              latency_mean_s=mean([r.get("latency_mean_s") for r in rows]))
    for k in ("ac_bitmap_barred_mean", "ab_per_nrsrp_thresh2_share", "ab_per_nrsrp_thresh1_share", "rar_late_frac",
              "max_dl_wait_s", "tx_per_msg", "fifo_violations", "window_violations", "fifo_inversions",
              "responses_deferred", "msg3_not_granted", "rar_pdus", "preambles", "msg3_collisions", "n_arrivals",
              "cr_expiries", "stale_finals", "barring_checks_barred", "wall_s"):
        if k in rows[0]:
            op[k] = mean([r[k] for r in rows])
    if "dl_busy_s" in rows[0]:
        op["dl_utilisation_mean"] = mean([r["dl_busy_s"] / r["sim_s"] for r in rows])
    if "offered_rate_pkts_s_upper_q" in rows[0]:
        op["offered_rate_q"] = rows[0]["offered_rate_pkts_s_upper_q"]
    if "acks" in rows[0]:
        op["acks_per_tx"] = mean([r["acks"] / r["transmissions"] for r in rows])
        op["no_ack_slot_per_rx"] = mean([r["no_ack_slot"] / max(r["received"], 1) for r in rows])
    res.setdefault("operating_point", {})[nm] = op
# sensitivities of the barring controller (three seeds) against the same seeds of the main run
S = F("nb_sens.jsonl")
if S:
    rows = load(S)
    keys = sorted({json.dumps({k: v for k, v in r["kw"].items() if k != "scen"}, sort_keys=True) + "|" + r["barring"]
                   for r in rows})
    base_seeds = None
    out = {}
    for k in keys:
        kw, pol = k.split("|")
        sub = [r for r in rows if json.dumps({a: b for a, b in r["kw"].items() if a != "scen"}, sort_keys=True) == kw
               and r["barring"] == pol]
        cr = crossings(sub)
        out[k] = summary(cr)
        base_seeds = sorted(cr)
    if base_seeds:
        for pol in ("ac", "none"):
            sc = [r["scale"] for r in rows if r["barring"] == pol] or [r["scale"] for r in rows]
            b = [r for r in load(NB, {"barring": pol}) if r["seed"] in base_seeds
                 and min(sc) <= r["scale"] <= max(sc)]
            out["base|" + pol] = summary(crossings(b))
    res["barring_sensitivity"] = out
# scenario-load comparison and validation
SL = F("scen_load.jsonl")
if SL:
    tab = {}
    rows_sl = load(SL)
    fp_rows = load(F("scen_load_fp.jsonl")) if F("scen_load_fp.jsonl") else []
    fp_stacks = {r.get("stack") for r in fp_rows}
    rows_sl = [r for r in rows_sl if r.get("stack") not in fp_stacks] + fp_rows   # footprint-population runs
    for r in rows_sl:
        if "error" in r:
            continue
        k = "%s|%s|%s" % (r["scenario"], r["stack"], r.get("barring"))
        t = tab.setdefault(k, dict(pdr=[], conf=[], lat=[], e=[], causes=[], frozen=r.get("frozen"),
                                    bar=[], late=[], exp=[], lost=[], lvl=[]))
        t["pdr"].append(r["pdr_deadline"]); t["conf"].append(r.get("pdr_deadline_confirmed"))
        t["lat"].append(r.get("latency_mean_s")); t["e"].append(r["energy_per_msg_j"]); t["causes"].append(r["causes"])
        t["bar"].append([r.get(x) for x in ("ac_bitmap_barred_mean", "ab_per_nrsrp_thresh2_share",
                                             "ab_per_nrsrp_thresh1_share")])
        t["late"].append(r.get("rar_late_frac"))
        t["exp"].append(r.get("expired_frac")); t["lost"].append(r.get("lost_frac")); t["lvl"].append(r.get("by_level"))
    for k, t in tab.items():
        tab[k] = dict(pdr=mean(t["pdr"]), confirmed=mean(t["conf"]), latency_mean_s=mean(t["lat"]),
                      energy_j=mean(t["e"]), n=len(t["pdr"]),
                      causes={c: mean([x[c] for x in t["causes"]]) for c in t["causes"][0]},
                      barring=[mean([b[i] for b in t["bar"]]) for i in range(3)] if t["bar"][0][0] is not None else None,
                      rar_late_frac=mean(t["late"]), frozen=t["frozen"], expired_frac=mean(t["exp"]),
                      lost_frac=mean(t["lost"]),
                      by_level=({l: {q: mean([x[l][q] for x in t["lvl"]]) for q in ("share", "on_time", "blocked")}
                                 for l in t["lvl"][0]} if t["lvl"][0] else None))
    res["scenario_load"] = tab
V = os.path.join(D, "validation_chrono.json")
if os.path.exists(V):
    res["validation"] = json.load(open(V))
json.dump(res, open(OUT, "w"), indent=1, default=str)
print("wrote", OUT, "blocks:", sorted(k for k in res if k not in ("ratios",)))
