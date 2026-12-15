"""Summarize the v2.1 chronological runs (chrono_v21_runs.py) into frozen/chrono_v21.json.

Usage: PYTHONPATH=. python3 scripts/chrono_summary_v21.py RUNS.jsonl[,RUNS2.jsonl] [COMMIT]"""
import json
import math
import os
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(__file__))
from chrono_capacity import contention_ok, crossings, summary, tint  # noqa: E402
from chrono_v21_runs import CELL, SWP  # noqa: E402
from ntnsim import cellsim as CS  # noqa: E402
from ntnsim.engine import Case  # noqa: E402

rows = []
for f in sys.argv[1].split(","):
    for line in open(f):
        r = json.loads(line)
        if "error" in r:
            print("ERROR", r["tag"], r["error"])
            continue
        rows.append(r)
by = defaultdict(list)
for r in rows:
    p = r["tag"].split("|")
    if p[0] == "phase":                 # phase|stack|start (one seed)
        by[r["tag"]].append(r)
    else:
        by["|".join(p[:-1]) if p[-1].isdigit() else "|".join(p[:-2] + p[-1:])].append(r)


def mean(v):
    v = [x for x in v if x is not None]
    return sum(v) / len(v) if v else None


def agg(rs, confirmed_key="pdr_deadline_confirmed"):
    n = len(rs)
    h = [sum(x) / n for x in zip(*[r["lat_hist"] for r in rs])]
    ls = CS.lat_summary(h, 1.0)
    pd = [r["pdr_deadline"] for r in rs]
    m, lo, hi = tint(pd)
    out = dict(pdr=m, pdr_ci95=(lo, hi), pdr_seeds=pd, n=n,
               pdr_any=mean([r["pdr"] for r in rs]),
               confirmed=mean([r.get(confirmed_key) for r in rs]),
               energy_j=mean([r["energy_per_msg_j"] for r in rs]),
               latency_mean_s=mean([r["latency_mean_s"] for r in rs]),
               latency_p50_s=ls["p50"], latency_p95_s=ls["p95"],
               lat_hist=h,
               causes={k: mean([r["causes"][k] for r in rs]) for k in rs[0]["causes"]},
               devices_per_km2=rs[0]["devices_per_km2"], devices_in_cell_at_45=rs[0]["devices_in_cell_at_45"])
    for k in ("rar_late_frac", "acks_refused_by_duty", "acks", "no_ack_slot", "tx_per_msg", "transmissions",
              "received", "other_network_tx", "blanked_elements", "barring_checks_barred"):
        if k in rs[0]:
            out[k] = mean([r.get(k) for r in rs])
    if "by_level" in rs[0]:
        out["by_level"] = {l: {kk: mean([r["by_level"][l][kk] for r in rs]) for kk in ("share", "on_time", "blocked")}
                           for l in rs[0]["by_level"]}
    return out


S = dict(commit=sys.argv[2] if len(sys.argv) > 2 else None, scen={}, sens={}, dls={}, retx={}, phase={}, tn={},
         swp={}, capacity={})
for k, rs in by.items():
    p = k.split("|")
    g = p[0]
    if g == "scen":                       # scen|sc|st|variant
        S["scen"]["|".join(p[1:])] = agg(rs)
    elif g in ("sens", "dls"):            # g|st|case
        S[g].setdefault(p[1], {})[p[2]] = agg(rs)
    elif g == "retx":                     # retx|st|nb or offtime
        S["retx"]["|".join(p[1:])] = agg(rs)
    elif g == "phase":
        S["phase"].setdefault(p[2], {})[p[1]] = mean([r["pdr_deadline"] for r in rs])
    elif g == "tn":
        S["tn"][p[1]] = agg(rs)
# load sweeps: goodput, contention and service capacity
for st in SWP:
    rs = [r for r in rows if r["tag"].startswith("swp|%s|" % st) and not r["tag"].endswith("|conf")]
    rc = [r for r in rows if r["tag"].startswith("swp|%s|" % st) and r["tag"].endswith("|conf")]
    if not rs:
        continue
    case = Case(st, "utility_wells")
    bits = 8 * case.sc["payload_b"]
    pts = defaultdict(list)
    for r in rs:
        pts[r["scale"]].append(r)
    curve = []
    for sc_, g in sorted(pts.items()):
        nd = g[0]["devices_in_cell_at_45"]
        pdr = mean([r["pdr_deadline"] for r in g])
        cont = mean([1 - contention_ok(r) for r in g])
        conf = mean([r.get("pdr_deadline_confirmed") for r in rc if r["scale"] == sc_]) if st not in CELL else \
            mean([r["pdr_deadline_confirmed"] for r in g])
        curve.append(dict(scale=sc_, devices_per_cell=nd, devices_per_km2=g[0]["devices_per_km2"], pdr=pdr,
                          pdr_seeds=[r["pdr_deadline"] for r in g], contention_loss=cont, confirmed=conf,
                          goodput_bps=nd / case.sc["interval_s"] * pdr * bits, n=len(g)))
    svc = summary(crossings(rs, "pdr_deadline", 0.9))
    con = summary(crossings(rs, contention_ok, 0.9))
    S["swp"][st] = curve
    S["capacity"][st] = dict(service=svc, contention=con)
# transmit policy 'wait for 30 degrees': LoRa SF12 array control swept; small-satellite controls at two loads
pol = {}
rl = [r for r in rows if r["tag"].startswith("pol|CTRL-LORA-SF12|")]
if rl:
    pol["CTRL-LORA-SF12"] = dict(service=summary(crossings(rl, "pdr_deadline", 0.9)), contention=summary(crossings(rl, contention_ok, 0.9)),
                                 curve=sorted([(r["scale"], r["devices_per_km2"], r["pdr_deadline"]) for r in rl]))
for st in ("CTRL-SS-NBIOT", "CTRL-SS-LRFHSS", "CTRL-SS-LORA-SF12"):
    rs = [r for r in rows if r["tag"].startswith("pol|%s|" % st)]
    if rs:
        pol[st] = {str(x): mean([r["pdr_deadline"] for r in rs if r["scale"] == x]) for x in sorted(set(r["scale"] for r in rs))}
S["pol"] = pol
S["n_runs"] = len(rows)
os.makedirs("frozen", exist_ok=True)
json.dump(S, open(os.environ.get("V21_OUT", "frozen/chrono_v21.json"), "w"), indent=1, default=str)
print("runs", len(rows), "groups", {g: len(S[g]) for g in ("scen", "sens", "dls", "retx", "phase", "tn", "swp")})
for st, c in S["capacity"].items():
    print(st, "service", c["service"]["mean"], c["service"]["boundary"][:1], "contention", c["contention"]["mean"],
          c["contention"]["ci95"], c["contention"]["boundary"][:1])
