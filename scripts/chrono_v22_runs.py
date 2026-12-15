"""v2.2: rerun every chronological run of releases 2.0 and 2.1 with the corrected access timing, and add the
sensitivities that the review of v19 asked for.

Groups:
  v20      every run of frozen/chrono_runs/*.jsonl (array curves, scenario load, sensitivities), same stack,
           scenario, scale, seed and keyword arguments, plus two lower grid points (0.5 and 0.7 of the lowest
           scale) on every cellular curve so that lower crossings stay bracketed
  v21      every run of scripts/chrono_v21_runs.py (all stacks, scenario load, sensitivities, sweeps)
  v22sens  NB-IoT control curves (utility wells, barring ac and none, 3 seeds) for: the information-rich
           controller, NPDCCH G = 2 and 8, contention-resolution timer pp8, the v2.1 timing (no timer on the
           successful path, no window offset, no search-space alignment, per-device grant), and no backoff
           indicator rule
Usage: PYTHONPATH=. NTNSIM_LIB_CACHE=/tmp/libcache python3 scripts/chrono_v22_runs.py OUTDIR GROUP[,GROUP] [WORKERS]
Lines already present (by tag) are skipped."""
import glob
import json
import os
import sys
import time
from multiprocessing import Pool

CURVE_FILES = ("nb_main", "op_nb", "op_ltem", "nb_pol30", "agri_nb", "log_nb", "nb_sens")
SKIP_KEYS = ("km2_nominal", "wall_s")


def v20_jobs():
    jobs = []
    for f in sorted(glob.glob("frozen/chrono_runs/*.jsonl")):
        name = os.path.basename(f)[:-6]
        if name.startswith("scen_load"):          # superseded by the scenario runs of group v21
            continue
        rows = [json.loads(l) for l in open(f)]
        cell = "barring" in rows[0]
        extra = []
        if cell and name in CURVE_FILES:
            grp = {}
            for r in rows:
                k = json.dumps([r["stack"], r.get("barring"), r["kw"]], sort_keys=True)
                grp.setdefault(k, []).append(r)
            for k, g in grp.items():
                lo = min(r["scale"] for r in g)
                seeds = sorted({r["seed"] for r in g})
                for fr in (0.5, 0.7):
                    for sd in seeds:
                        extra.append(dict(g[0], scale=round(lo * fr, 6), seed=sd))
        for r in rows + extra:
            spec = dict(file=name, cell=cell, stack=r["stack"], scale=r["scale"], seed=r["seed"],
                        barring=r.get("barring"), confirmed=r.get("confirmed"), nbtrans=r.get("nbtrans"), kw=r.get("kw") or dict(scen=r["scenario"]))
            spec["tag"] = "v20|" + json.dumps(spec, sort_keys=True)
            jobs.append(spec)
    return jobs


def v22sens_jobs():
    jobs = []
    variants = {
        "oracle_controller": dict(bar_obs=False),
        "G8": dict(g_over={"npdcch_g_ra": 8}),
        "v21_timing": dict(cr_on_success=False, ra_offset=False, align=False, lvl_grant=False, bi_rule=False,
                           g_over={"npdcch_g_ra": 8, "cr_timer_pp": 8}),
    }
    scales = [s * 0.051 / 0.051 for s in (60, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260, 300, 360)]
    for vn, kw in variants.items():
        for bar in ("ac", "none"):
            if vn == "oracle_controller" and bar == "none":
                continue
            for sc in scales:
                for sd in (20261122, 20261123, 20261124):
                    spec = dict(file="v22sens_" + vn, cell=True, stack="CTRL-NBIOT", scale=sc, seed=sd, barring=bar,
                                confirmed=None, nbtrans=None, kw=dict(kw, scen="utility_wells"), variant=vn)
                    spec["tag"] = "v22sens|" + json.dumps(spec, sort_keys=True)
                    jobs.append(spec)
    return jobs


def run_one(spec):
    from ntnsim import cellsim as CS, lorasim as LS
    t = time.time()
    kw = dict(spec["kw"])
    scen = kw.pop("scen")
    kw.pop("confirmed", None); kw.pop("nbtrans", None)       # passed explicitly below
    try:
        if spec["cell"]:
            r = CS.run(spec["stack"], scen, spec["scale"], seed=spec["seed"], barring=spec["barring"], **kw)
        else:
            r = LS.run(spec["stack"], scen, spec["scale"], seed=spec["seed"], confirmed=bool(spec["confirmed"]),
                       nbtrans=int(spec["nbtrans"] or 1), **kw)
    except Exception as e:  # noqa: BLE001
        return dict(spec, error=repr(e))
    r.pop("trace", None)
    r["lat_hist"] = [round(x, 10) for x in r["lat_hist"]]
    r.update(file=spec["file"], tag=spec["tag"], kw=spec["kw"], wall_s=round(time.time() - t, 2))
    if "variant" in spec:
        r["variant"] = spec["variant"]
    return r


if __name__ == "__main__":
    outdir, groups = sys.argv[1], sys.argv[2].split(",")
    nw = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "runs_v22.jsonl")
    done = set()
    if os.path.exists(path):
        for l in open(path):
            try:
                done.add(json.loads(l)["tag"])
            except Exception:  # noqa: BLE001
                pass
    jobs = []
    if "v20" in groups:
        jobs += v20_jobs()
    if "v22sens" in groups:
        jobs += v22sens_jobs()
    jobs = [j for j in jobs if j["tag"] not in done]
    # long runs first
    jobs.sort(key=lambda j: -j["scale"] if j["cell"] else -j["scale"] / 10)
    print("jobs", len(jobs), flush=True)
    t0 = time.time()
    with Pool(nw, maxtasksperchild=20) as pool, open(path, "a") as fh:
        for i, r in enumerate(pool.imap_unordered(run_one, jobs)):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if i % 20 == 0:
                print(i, len(jobs), round(time.time() - t0), "s", r.get("error", ""), flush=True)
    print("done", round(time.time() - t0), "s", flush=True)
