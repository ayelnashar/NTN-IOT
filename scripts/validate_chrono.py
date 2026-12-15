"""Verification of the chronological simulators (v2.0 to v2.2). Writes validation_chrono.json.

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
    percentage point at the scenario density for the array stacks (no queueing, so the two must agree). v2.2: the
    cellular runs use the release 2.1 access rules that the stationary engine shares; the v2.2 value is reported.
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
    5 s, 1 min, 5 min, 15 min and 30 min agree within 0.03.
v2.2 (review of v19):
C10 now covers all nine broad-footprint stacks in two forms: isolated (co-channel interference removed in both
    models, so only link, timing and contact logic remain; pass/fail as above) and at 1 % load with the actual
    co-traffic (reported, not tested: the site devices transmit together at the start of each contact, which the
    stationary engine smooths).
C11 Independent replay of the NB-IoT timing rules from a per-event log: every response is received inside a window
    that opens 4 subframes (41 from 64 repetitions) after the last preamble subframe plus the round trip and lasts
    min(10 Rmax G, 10.24 s); every preamble lasts its repetitions plus a 40 ms gap per 64 repetitions; every final
    message and Msg3 retransmission grant is received before the end of the last Msg3 transmission plus the round
    trip plus min(64 Rmax G, 10.24 s). The rules are computed here from the standard, not taken from the simulator.
C12 LoRaWAN acknowledgements: none ends after the contact, for every confirmed stack."""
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
import os  # noqa: E402
PART = os.environ.get("VAL_PART", "all")   # all, base, or c10:<stack> (separate processes keep memory bounded)
V21 = dict(cr_on_success=False, ra_offset=False, align=False, lvl_grant=False, bi_rule=False, rar_defer=False,
           g_over={"npdcch_g_ra": 8, "cr_timer_pp": 8})
if PART in ("all", "base"):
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
    # The stationary model keeps the access abstraction of release 2.1: a message whose Msg3 fails ends, each device has
    # its own grant, and there is no timer on the successful path. The chronological simulators reproduce it with those
    # rules switched back (V21); the release 2.2 value, where a failed Msg3 restarts random access, is reported beside it.
    for st, mod in (("OP-LB-NBIOT", CS), ("OP-LB-LTEM", CS), ("CTRL-NBIOT", CS), ("CTRL-LRFHSS", LS)):
        r = mod.run(st, "utility_wells", 1.0, seed=20261122, cache_dir=CD, **(V21 if mod is CS else {}))
        r22 = mod.run(st, "utility_wells", 1.0, seed=20261122, cache_dir=CD) if mod is CS else r
        vals = []
        for sd in (20261122, 20261123, 20261124):
            vals.append(run_case(st, "utility_wells", g_over=dict(seed=sd), cache_dir=CD)["pdr_deadline"])
        s = sum(vals) / len(vals)
        check("C4_light_load_%s" % st, abs(r["pdr_deadline"] - s) <= 0.01, chronological=r["pdr_deadline"],
              chronological_v22_rules=r22["pdr_deadline"], stationary_mean_3_seeds=s, stationary=vals,
              rules="release 2.1 access rules" if mod is CS else "unchanged")
    for st, mod, km2, n0 in (("CTRL-NBIOT", CS, 9.5, 1600), ("CTRL-LRFHSS", LS, 11.0, 400)):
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
FP = (("OP-MSS-NBIOT", CS), ("CTRL-SS-NBIOT", CS), ("CTRL-SS-LRFHSS", LS), ("IO-ISM-LRFHSS", LS),
      ("IO-SBAND-LRFHSS-HP", LS), ("IO-ISM-LORA-SF10", LS), ("IO-ISM-LORA-SF12", LS), ("IO-SBAND-LRFHSS", LS),
      ("CTRL-SS-LORA-SF12", LS))


def c10(st, mod, isolated):
    ch, mc, hs, lats = [], [], [], []
    iso = isolated and mod is LS            # cellular access at 1 % load has no contention to remove
    for sd in (20261122, 20261123, 20261124):
        kw = dict(capture_db=-1e9) if iso else (dict(V21) if (isolated and mod is CS) else {})
        r = mod.run(st, "utility_wells", 0.01, seed=sd, cache_dir=CD, probe_q=1.0, **kw)
        ch.append(r["pdr_deadline"]); hs.append(r["lat_hist"])
        go = dict(seed=sd, capture_db=-1e9) if iso else dict(seed=sd)
        go["n_mc"] = 12000                  # v2.2: four times the default sample, for the latency shares
        m = run_case(st, "utility_wells", scen_over=dict(load_scale=0.01), g_over=go, cache_dir=CD, keep_samples=True)
        mc.append(m["pdr_deadline"]); lats += [x for x in m["latencies"] if x is not None]
    a, b = sum(ch) / 3, sum(mc) / 3
    h = [sum(x) for x in zip(*hs)]
    tot = sum(h)
    dmax = 0.0
    for x in XS:              # share of delivered messages within x; the histogram bin holding x is split evenly
        i = next(k for k, e in enumerate(edges) if e >= x)
        fc = (sum(h[:i]) + 0.5 * h[i]) / tot if tot else 0.0
        fm = sum(1 for v in lats if v <= x) / len(lats) if lats else 0.0
        dmax = max(dmax, abs(fc - fm))
    return a, b, dmax


FP = [x for x in FP if PART in ("all",) or PART == "c10:" + x[0]]
for st, mod in FP:
    a, b, dmax = c10(st, mod, True)
    check("C10_isolated_%s" % st, abs(a - b) <= 0.015 and dmax <= 0.03, chronological=a, stationary=b,
          max_latency_cdf_difference=dmax, latency_points_s=XS,
          interference="removed in both models" if mod is LS else "1 % load, release 2.1 access rules")
    a, b, dmax = c10(st, mod, False)
    out["C10_loaded_%s" % st] = dict(ok=None, chronological=a, stationary=b, max_latency_cdf_difference=dmax,
                                     note="1 % load with co-traffic; reported, not tested")
    print("C10_loaded_%s" % st, a, b, dmax, flush=True)
if PART in ("all", "base"):
    # C11: independent replay of the NB-IoT timing rules
    from ntnsim import presets as PR  # noqa: E402
    c = Case("CTRL-NBIOT", "utility_wells", cache_dir=CD)
    Gx = PR.GLOBAL["npdcch_g_ra"]
    rach = PR.RACH["NBIOT"]
    for pol, km2 in (("ac", 12.0), ("none", 12.0), ("ac", 6.0)):
        r = CS.run("CTRL-NBIOT", "utility_wells", km2 / 0.051, seed=20261122, barring=pol, cache_dir=CD, ev_log=3000000)
        bad = dict(pre=0, open=0, close=0, cr=0); n = dict(rar=0, fin=0, grant=0)
        for row in r["ev_log"]:
            typ, l = int(row[0]), int(row[1])
            reps = rach["ce"][l]["reps"]
            per = c.ra_rmax[l] * Gx * 1e-3
            if typ == 1:
                n["rar"] += 1
                t_end, rtt, rx0, rx1, t_o = row[2], row[3], row[4], row[5], row[7]
                if abs((t_end - t_o) - (reps * rach["preamble_s"] + ((reps - 1) // 64) * 0.040)) > 1e-9:
                    bad["pre"] += 1
                w0 = t_end + rtt + (0.004 if reps < 64 else 0.041)
                if rx0 < w0 - 1e-9:
                    bad["open"] += 1
                if rx1 > w0 + min(10 * per, 10.24) + 1e-9:
                    bad["close"] += 1
            else:
                n["fin" if typ == 2 else "grant"] += 1
                m3e, rtt, rx1 = row[2], row[3], row[6]
                if rx1 > m3e + rtt + min(64 * per, 10.24) + 1e-3:   # 1 ms: the round trip is sampled at the Msg3 time
                    bad["cr"] += 1
        check("C11_timing_replay_%s_%g" % (pol, km2), sum(bad.values()) == 0 and n["rar"] > 1000 and n["fin"] > 1000,
              events=n, violations=bad, log_full=len(r["ev_log"]) >= 3000000)
    # C12: acknowledgements end within the contact
    for st in ("IO-ISM-LRFHSS", "IO-SBAND-LRFHSS-HP", "CTRL-LRFHSS", "CTRL-SS-LRFHSS"):
        r = LS.run(st, "utility_wells", 1.0, seed=20261122, cache_dir=CD, confirmed=True)
        check("C12_ack_in_contact_%s" % st, r["acks_past_contact"] == 0 and r["acks"] > 0, acks=r["acks"],
              acks_past_contact=r["acks_past_contact"], acks_skipped_contact=r["acks_skipped_contact"])
out["all_pass"] = ok_all
out["wall_s"] = round(time.time() - t0)
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "validation_chrono.json", "w"), indent=1, default=str)
print("ALL PASS" if ok_all else "SOME FAILED")
