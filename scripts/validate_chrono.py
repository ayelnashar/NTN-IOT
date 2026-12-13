"""Verification of the chronological simulators (v2.0). Writes validation_chrono.json.

C1  Queue discipline: over a full day at and above capacity, no downlink job starts before it arrives or before
    the previous job ends, jobs reach the server in time order, and no response is sent outside its window.
C2  Preamble contention: observed number of devices that shared a preamble equals the exact expectation given the
    number of contenders per occasion, sum n (1 - (1 - 1/P)^(n-1)).
C3  LR-FHSS receiver: with a constant Poisson stream, no fading, no capture and equal powers, packet success
    agrees with the closed form of Ullah et al. (access.lrfhss_analytic) within 0.03.
C4  Light load: on-time delivery of the chronological simulators agrees with the stationary engine within one
    percentage point at the scenario density for the array stacks (no queueing, so the two must agree).
C5  Library size: delivery at capacity load changes by less than 0.005 when the device library per elevation
    degree is doubled.
C6  Conservation: every counted message finishes inside the run (no unfinished messages)."""
import json
import sys
import time

from ntnsim import access as A
from ntnsim import cellsim as CS
from ntnsim import lorasim as LS
from ntnsim.engine import Case, run_case

CD = "/tmp/tlcache"
out, ok_all = {}, True


def check(name, ok, **kw):
    global ok_all
    ok_all &= bool(ok)
    out[name] = dict(ok=bool(ok), **kw)
    print(name, "PASS" if ok else "FAIL", json.dumps(kw, default=str), flush=True)


t0 = time.time()
for pol in ("none", "ac"):
    for km2 in (12.0, 20.0):
        r = CS.run("CTRL-NBIOT", "utility_wells", km2 / 0.05, seed=20261122, barring=pol, cache_dir=CD)
        check("C1_fifo_window_%s_%g" % (pol, km2),
              r["fifo_violations"] == 0 and r["window_violations"] == 0 and r["fifo_inversions"] == 0,
              dl_jobs=r["dl_jobs"], rar_pdus=r["rar_pdus"], fifo_violations=r["fifo_violations"],
              window_violations=r["window_violations"], inversions=r["fifo_inversions"])
        e, o = r["preamble_collided_expected"], r["preamble_collided_observed"]
        check("C2_preamble_%s_%g" % (pol, km2), abs(o - e) / e < 0.005, expected=e, observed=o)
        check("C6_conservation_%s_%g" % (pol, km2), r["unfinished"] == 0, unfinished=r["unfinished"])
c = Case("CTRL-LRFHSS", "utility_wells", cache_dir=CD)
for lam in (10.0, 30.0, 60.0):
    r = LS.run("CTRL-LRFHSS", "utility_wells", 1.0, seed=7, cache_dir=CD, const_rate=lam, capture_db=1e9,
               g_over=dict(fade_k_los_db=80.0, fade_k_nlos_db=80.0), scen_over=dict(device_loss_db=-40.0), warm_s=0.0)
    a = A.lrfhss_analytic(lam, c.frame)
    check("C3_lrfhss_receiver_%g" % lam, abs(r["pdr"] - a) <= 0.03, simulated=r["pdr"], closed_form=a,
          packets=r["n_counted"])
for st, mod in (("OP-LB-NBIOT", CS), ("OP-LB-LTEM", CS), ("CTRL-NBIOT", CS), ("CTRL-LRFHSS", LS)):
    r = mod.run(st, "utility_wells", 1.0, seed=20261122, cache_dir=CD)
    vals = []
    for sd in (20261122, 20261123, 20261124):
        vals.append(run_case(st, "utility_wells", g_over=dict(seed=sd), cache_dir=CD)["pdr_deadline"])
    s = sum(vals) / len(vals)
    check("C4_light_load_%s" % st, abs(r["pdr_deadline"] - s) <= 0.01, chronological=r["pdr_deadline"],
          stationary_mean_3_seeds=s, stationary=vals)
for st, mod, km2, n0 in (("CTRL-NBIOT", CS, 12.0, 1600), ("CTRL-LRFHSS", LS, 11.0, 400)):
    a = mod.run(st, "utility_wells", km2 / 0.05, seed=20261124, cache_dir=CD, n_per_bin=n0)
    b = mod.run(st, "utility_wells", km2 / 0.05, seed=20261124, cache_dir=CD, n_per_bin=2 * n0)
    check("C5_library_%s" % st, abs(a["pdr_deadline"] - b["pdr_deadline"]) < 0.005,
          per_degree=n0, base=a["pdr_deadline"], doubled=b["pdr_deadline"])
out["all_pass"] = ok_all
out["wall_s"] = round(time.time() - t0)
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "validation_chrono.json", "w"), indent=1, default=str)
print("ALL PASS" if ok_all else "SOME FAILED")
