"""Verification of the chronological simulators (v2.0). Writes validation_chrono.json.

C1  Queue discipline: over a full day at and above capacity, no downlink job starts before it arrives or before
    the previous job ends, jobs reach the server in time order, and no response is sent outside its window.
C2  Preamble contention: observed number of devices that shared a preamble equals the exact expectation given the
    number of contenders per occasion, sum n (1 - (1 - 1/P)^(n-1)).
C3  LR-FHSS receiver: with a constant Poisson stream, no fading, no capture and equal powers, packet success
    agrees within 0.01 with an independent brute-force implementation of the same grid, hopping and overlap rule
    (ntnsim/lrref.py), for 20-byte (2.53 s) and 50-byte (4.07 s) packets; the closed form of Ullah et al., which
    treats hops as independent, is reported beside it. (v2.0 compared with the closed form alone, at 20 bytes,
    and missed a receiver error that affected only packets longer than 3 s.)
C4  Light load: on-time delivery of the chronological simulators agrees with the stationary engine within one
    percentage point at the scenario density for the array stacks (no queueing, so the two must agree).
C5  Library size: delivery at capacity load changes by less than 0.005 when the device library per elevation
    degree is doubled.
C6  Conservation: every counted message finishes inside the run (no unfinished messages).
v2.1:
C7  Duty budget: the acknowledgements of the ISM stack never exceed 10% on-time in any one-hour window (and,
    with the off-time rule, each follows the previous one by at least T(1/d - 1)).
C8  LoRa receiver: with a constant Poisson stream, no fading, no capture and equal powers, the success of packets
    whose link closes agrees with pure ALOHA, exp(-2G) per channel, within 0.01.
C9  Other networks and copies: other-network transmissions equal the configured share of the modeled
    network's, and blind copies multiply the transmissions per message where they fit in the contact.
C10 Light load on broad footprints: with every message a probe at the site's release profile, on-time delivery
    agrees with the stationary engine within 1.5 percentage points, and the shares of delivered messages within
    5 s, 1 min, 5 min, 15 min and 30 min agree within 0.03."""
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
from ntnsim import lrref  # noqa: E402
for scn, lab in (("utility_wells", "20B"), ("disaster_urban", "50B")):
    c = Case("CTRL-LRFHSS", scn, cache_dir=CD)
    for lam in (10.0, 30.0, 60.0):
        sims = [LS.run("CTRL-LRFHSS", scn, 1.0, seed=sd, cache_dir=CD, const_rate=lam, capture_db=1e9,
                       g_over=dict(fade_k_los_db=80.0, fade_k_nlos_db=80.0), scen_over=dict(device_loss_db=-40.0),
                       warm_s=0.0)["pdr"] for sd in (7, 8, 9)]
        refs = [lrref.success(lam, c.frame, horizon_s=3600.0, seed=sd)[0] for sd in (11, 12, 13)]
        a_, b_ = sum(sims) / 3, sum(refs) / 3
        check("C3_lrfhss_receiver_%s_%g" % (lab, lam), abs(a_ - b_) <= 0.01, simulated=a_, brute_force_reference=b_,
              closed_form_ullah=A.lrfhss_analytic(lam, c.frame), airtime_s=c.toa)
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
# ---------------------------------------------------------------- v2.1
r = LS.run("IO-ISM-LRFHSS", "utility_wells", 1.0, seed=20261122, cache_dir=CD, confirmed=True, ack_log=200000)
log = sorted(r["ack_log"])
d, H = 0.10, 3600.0
worst, j = 0.0, 0
ends = [a + t for a, t, w in log]
for i, (a, t, w) in enumerate(log):          # every one-hour window that ends with an acknowledgement
    ws = ends[i] - H
    while ends[j] <= ws:
        j += 1
    on = sum(min(ends[k], ends[i]) - max(log[k][0], ws) for k in range(j, i + 1))
    worst = max(worst, on)
check("C7_duty_hour_ISM", worst <= d * H + 1e-6 and len(log) > 100, acks=len(log), worst_hour_on_time_s=worst,
      limit_s=d * H, refused_by_duty=r["acks_refused_by_duty"])
r = LS.run("IO-ISM-LRFHSS", "utility_wells", 1.0, seed=20261122, cache_dir=CD, confirmed=True, ack_log=200000,
           duty_mode="offtime")
log = sorted(r["ack_log"])
gaps = [log[i + 1][0] - (log[i][0] + log[i][1]) - log[i][1] * (1 / d - 1) for i in range(len(log) - 1)]
check("C7_duty_offtime_ISM", min(gaps) >= -1e-9 and len(log) > 100, acks=len(log), min_slack_s=min(gaps))
import math  # noqa: E402
cl = Case("IO-ISM-LORA-SF10", "utility_wells", cache_dir=CD)
for G in (0.1, 0.3, 0.6):
    lam = G * cl.st["channels"] / cl.toa
    ok_, col_, n_, lf_ = 0.0, 0.0, 0.0, 0.0
    for sd in (7, 8, 9):
        r = LS.run("IO-ISM-LORA-SF10", "utility_wells", 1.0, seed=sd, cache_dir=CD, const_rate=lam, capture_db=1e9,
                   stack_over=dict(ism="off", other_networks_load=0.0), g_over=dict(fade_k_los_db=80.0, fade_k_nlos_db=80.0),
                   scen_over=dict(device_loss_db=-40.0), warm_s=0.0)
        ok_ += r["causes"]["ok"]; col_ += r["causes"]["collision"]; n_ += r["n_counted"]; lf_ += r["causes"]["snr"] / 3
    a = math.exp(-2 * G)
    sim = ok_ / (ok_ + col_)                                 # among packets whose link closes
    check("C8_lora_aloha_G%g" % G, abs(sim - a) <= 0.01, simulated=sim, pure_aloha=a, packets=n_, link_failures=lf_)
r = LS.run("IO-ISM-LRFHSS", "utility_wells", 1.0, seed=20261122, cache_dir=CD)
check("C9_other_networks", abs(r["other_network_tx"] / r["transmissions"] - 1.0) < 0.03,
      modeled_tx=r["transmissions"], other_tx=r["other_network_tx"], configured_share=1.0)
r1 = LS.run("CTRL-LRFHSS", "utility_wells", 1.0, seed=20261122, cache_dir=CD)
r3 = LS.run("CTRL-LRFHSS", "utility_wells", 1.0, seed=20261122, cache_dir=CD, stack_over=dict(copies=3))
check("C9_blind_copies", abs(r3["tx_per_msg"] - 3.0) < 0.05 and abs(r1["tx_per_msg"] - 1.0) < 1e-3,
      tx_per_msg_1=r1["tx_per_msg"], tx_per_msg_3=r3["tx_per_msg"])
edges = CS.lat_edges()
XS = (5.0, 60.0, 300.0, 900.0, 1800.0)
for st, mod in (("OP-MSS-NBIOT", CS), ("CTRL-SS-NBIOT", CS), ("CTRL-SS-LRFHSS", LS), ("IO-ISM-LRFHSS", LS),
                ("IO-SBAND-LRFHSS-HP", LS)):
    ch, mc, hs, lats = [], [], [], []
    for sd in (20261122, 20261123, 20261124):
        r = mod.run(st, "utility_wells", 0.01, seed=sd, cache_dir=CD, probe_q=1.0)
        ch.append(r["pdr_deadline"]); hs.append(r["lat_hist"])
        m = run_case(st, "utility_wells", scen_over=dict(load_scale=0.01), g_over=dict(seed=sd), cache_dir=CD,
                     keep_samples=True)
        mc.append(m["pdr_deadline"]); lats += [x for x in m["latencies"] if x is not None]
    a, b = sum(ch) / 3, sum(mc) / 3
    h = [sum(x) for x in zip(*hs)]
    tot = sum(h)
    dmax = 0.0
    for x in XS:              # share of delivered messages within x; the histogram bin holding x is split evenly
        i = next(k for k, e in enumerate(edges) if e >= x)
        fc = (sum(h[:i]) + 0.5 * h[i]) / tot
        fm = sum(1 for v in lats if v <= x) / len(lats)
        dmax = max(dmax, abs(fc - fm))
    check("C10_light_load_%s" % st, abs(a - b) <= 0.015 and dmax <= 0.03, chronological=a, stationary=b,
          max_latency_cdf_difference=dmax, latency_points_s=XS)
out["all_pass"] = ok_all
out["wall_s"] = round(time.time() - t0)
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "validation_chrono.json", "w"), indent=1, default=str)
print("ALL PASS" if ok_all else "SOME FAILED")
