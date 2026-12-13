"""v2.1: every remaining load-dependent result from the chronological simulators.

Groups (tag prefix):
  scen   scenario load, all 14 stacks x 4 scenarios x 3 seeds (3GPP: barring ac and none; LoRa family: unconfirmed
         and confirmed), with latency histograms
  sens   one-at-a-time sensitivities, utility wells, 3 seeds
  dls    downlink and acknowledgment sensitivities, utility wells, 3 seeds
  retx   LoRaWAN confirmed uplinks with NbTrans 3 and 8, and the off-time duty rule
  swp    load sweeps of the stacks without an array (and the LoRa SF12 control on the array), 3 seeds
  phase  arrival windows starting at 6, 12 and 18 h, one seed
  pol    transmit policy 'wait for 30 degrees' for the LoRa SF12 array control (load sweep) and the small-satellite
         controls (light load and scenario load)
  ism    ISM activity levels; tn: co-channel terrestrial network for the operator stack

Usage: PYTHONPATH=. NTNSIM_LIB_CACHE=/tmp/libcache python3 scripts/chrono_v21_runs.py OUT.jsonl [GROUP,...] [WORKERS]
Lines already in OUT.jsonl (by tag) are skipped."""
import json
import os
import sys
import time
from multiprocessing import Pool

from ntnsim import presets as PR

SEEDS = [20261122, 20261123, 20261124]
SCEN = ["utility_wells", "agri_water", "logistics", "disaster_urban"]
CELL = ["OP-LB-NBIOT", "OP-LB-LTEM", "OP-MSS-NBIOT", "CTRL-NBIOT", "CTRL-SS-NBIOT"]
LORA = ["IO-ISM-LRFHSS", "IO-ISM-LORA-SF10", "IO-ISM-LORA-SF12", "IO-SBAND-LRFHSS", "IO-SBAND-LRFHSS-HP",
        "CTRL-LRFHSS", "CTRL-LORA-SF12", "CTRL-SS-LRFHSS", "CTRL-SS-LORA-SF12"]
ALL = CELL + LORA
UW = "utility_wells"
RACH3 = dict(PR.RACH["NBIOT"], ce=[dict(reps=2, period_s=0.16, preambles=24), dict(reps=16, period_s=0.32, preambles=36),
                                   dict(reps=128, period_s=1.28, preambles=36)])
RACH4 = dict(PR.RACH["NBIOT"], ce=[dict(reps=2, period_s=0.16, preambles=96), dict(reps=16, period_s=0.32, preambles=48),
                                   dict(reps=128, period_s=1.28, preambles=48)])
SENS = {
    "IO-ISM-LRFHSS": [
        ("ISM interference off", dict(ism="off"), {}), ("ISM interference medium", dict(ism="medium"), {}),
        ("ISM interference high", dict(ism="high"), {}),
        ("dense constellation (64 sats)", dict(const="iot_dense"), {}), ("no polarisation loss", {}, dict(pol_loss_db=0.0)),
        ("device antenna 0 dBi", dict(g_dev_dbi=0.0), {}), ("transmit at pass maximum", {}, dict(tx_policy="best_in_pass")),
        ("3 blind copies", dict(copies=3), {}), ("LR-FHSS DR10 (336 kHz, 688 ch)", dict(dr="DR10"), {}),
        ("no other networks in band", dict(other_networks_load=0.0), {})],
    "IO-ISM-LORA-SF12": [("ISM interference off", dict(ism="off"), {}), ("ISM interference medium", dict(ism="medium"), {}),
                         ("ISM interference high", dict(ism="high"), {})],
    "OP-MSS-NBIOT": [
        ("dense constellation (64 sats)", dict(const="iot_dense"), {}), ("no polarisation loss", {}, dict(pol_loss_db=0.0)),
        ("transmit at pass maximum", dict(tx_policy="best_in_pass"), {}),
        ("pass-aware policy (wait for 30 deg)", dict(tx_policy="elev_threshold"), {}),
        ("deployable 12 dBi antenna", dict(sat="smallsat_deployable"), {}),
        ("3x NPRACH preambles at CE1/CE2", dict(rach=RACH3), {}),
        ("4 NB-IoT carriers per beam", dict(carriers_per_beam=4, rach=RACH4), {})],
    "OP-LB-NBIOT": [
        ("co-channel TN, realised pattern", dict(coexistence="cochannel"), {}),
        ("co-channel TN, S.1528 envelope (bound)", dict(coexistence="cochannel"), dict(sidelobe_model="s1528")),
        ("64 m2 array instead of 223 m2", dict(sat="d2d_array_64m2"), {}), ("60-satellite constellation", dict(const="d2d_60"), {}),
        ("pass-aware policy (wait for 30 deg)", dict(tx_policy="elev_threshold"), {}),
        ("256 active beams per satellite", dict(beams_per_sat=256), {})],
    "CTRL-NBIOT": [
        ("link-level repetition efficiency (optimistic)", {}, dict(nbiot_calibration="link_level")),
        ("legacy continuous rate model", {}, dict(nbiot_model="continuous")),
        ("link adaptation minimises airtime", {}, dict(nbiot_objective="airtime")),
        ("TR 38.811 nearest reference angle", {}, dict(angle_mode="nearest")),
        ("coherence time 1 ms (independent HARQ fading)", {}, dict(coh_s=0.001)), ("coherence time 10 s", {}, dict(coh_s=10.0))],
    "CTRL-LRFHSS": [("TR 38.811 nearest reference angle", {}, dict(angle_mode="nearest")),
                    ("coherence time 10 s", {}, dict(coh_s=10.0))],
}
DLS = {
    "OP-MSS-NBIOT": [("oracle coverage level max(UL, DL)", {}, dict(ce_select="max_ul_dl")),
                     ("satellite downlink EIRP +6 dB", {}, dict(dl_eirp_offset_db=6.0)),
                     ("acquisition limit -20 dB", {}, dict(dl_floor_db=-20.0))],
    "OP-LB-NBIOT": [("satellite downlink EIRP -6 dB", {}, dict(dl_eirp_offset_db=-6.0)), ("frequency reuse 1", {}, dict(dl_reuse=1))],
    "IO-ISM-LRFHSS": [("acknowledgement at SF12 (RP002 default RX2)", dict(dl_sf=12), {}), ("acknowledgement at SF9", dict(dl_sf=9), {}),
                      ("full-duplex gateway (no blanking)", dict(gw_half_duplex=False), {}),
                      ("dense constellation (64 sats)", dict(const="iot_dense"), {}), ("ISM interference off", dict(ism="off"), {})],
    "IO-SBAND-LRFHSS-HP": [("RX2 only (one window)", dict(ack_windows=1), {}),
                           ("EU868 RX1 mapping (SF11), RX1 first", {}, dict(rx1_mapping="eu868", ack_policy="rx1_first")),
                           ("acknowledgement at SF12", dict(dl_sf=12), {}),
                           ("satellite downlink EIRP +6 dB", {}, dict(dl_eirp_offset_db=6.0))],
}
SWP = {st: [0.01, 0.0316, 0.1, 0.316, 1.0, 3.16, 10.0, 31.6] for st in
       ["OP-MSS-NBIOT", "CTRL-SS-NBIOT", "CTRL-SS-LRFHSS", "IO-ISM-LRFHSS", "IO-ISM-LORA-SF10", "IO-ISM-LORA-SF12",
        "IO-SBAND-LRFHSS", "IO-SBAND-LRFHSS-HP", "CTRL-SS-LORA-SF12"]}
SWP["CTRL-LORA-SF12"] = [0.01, 0.0316, 0.1, 0.178, 0.316, 0.562, 1.0, 1.78, 3.16, 10.0]


def J(tag, st, sc, scale, seed, **kw):
    return dict(tag=tag, stack=st, scenario=sc, scale=scale, seed=seed, kw=kw)


def jobs(groups):
    out = []
    if "scen" in groups:
        for sc in SCEN:
            for st in ALL:
                for sd in SEEDS:
                    if st in CELL:
                        for b in ("ac", "none"):
                            out.append(J("scen|%s|%s|%s|%d" % (sc, st, b, sd), st, sc, 1.0, sd, barring=b))
                    else:
                        for cf in (False, True):
                            out.append(J("scen|%s|%s|%s|%d" % (sc, st, "conf" if cf else "unc", sd), st, sc, 1.0, sd, confirmed=cf))
    if "sens" in groups:
        for st, lst in SENS.items():
            for name, so, go in lst:
                for sd in SEEDS:
                    kw = dict(stack_over=so or None, g_over=go or None)
                    kw.update(barring="ac") if st in CELL else kw.update(confirmed=False)
                    out.append(J("sens|%s|%s|%d" % (st, name, sd), st, UW, 1.0, sd, **kw))
    if "dls" in groups:
        for st, lst in DLS.items():
            for name, so, go in lst:
                for sd in SEEDS:
                    kw = dict(stack_over=so or None, g_over=go or None)
                    kw.update(barring="ac") if st in CELL else kw.update(confirmed=True)
                    out.append(J("dls|%s|%s|%d" % (st, name, sd), st, UW, 1.0, sd, **kw))
    if "retx" in groups:
        for st in ("IO-SBAND-LRFHSS-HP", "IO-ISM-LRFHSS", "IO-SBAND-LRFHSS"):
            for nb in (3, 8):
                for sd in SEEDS:
                    out.append(J("retx|%s|%d|%d" % (st, nb, sd), st, UW, 1.0, sd, confirmed=True, nbtrans=nb))
        for sd in SEEDS:
            out.append(J("retx|IO-ISM-LRFHSS|offtime|%d" % sd, "IO-ISM-LRFHSS", UW, 1.0, sd, confirmed=True, duty_mode="offtime"))
    if "swp" in groups:
        for st, scales in SWP.items():
            for x in scales:
                for sd in SEEDS:
                    kw = dict(barring="ac") if st in CELL else dict(confirmed=False)
                    out.append(J("swp|%s|%g|%d" % (st, x, sd), st, UW, x, sd, **kw))
                    if st in LORA and x <= 0.0316:
                        out.append(J("swp|%s|%g|%d|conf" % (st, x, sd), st, UW, x, sd, confirmed=True))
    if "phase" in groups:
        for t0 in (21600.0, 64800.0):
            for st in ALL:
                kw = dict(barring="ac") if st in CELL else dict(confirmed=False)
                out.append(J("phase|%s|%d" % (st, t0), st, UW, 1.0, SEEDS[0], g_over=dict(arrival_start_s=t0), **kw))
    if "pol" in groups:
        go = dict(tx_policy="elev_threshold")
        for x in SWP["CTRL-LORA-SF12"]:
            for sd in SEEDS:
                out.append(J("pol|CTRL-LORA-SF12|%g|%d" % (x, sd), "CTRL-LORA-SF12", UW, x, sd, confirmed=False, stack_over=go))
        for st in ("CTRL-SS-NBIOT", "CTRL-SS-LRFHSS", "CTRL-SS-LORA-SF12"):
            for x in (0.01, 1.0):
                for sd in SEEDS:
                    kw = dict(barring="ac") if st in CELL else dict(confirmed=False)
                    out.append(J("pol|%s|%g|%d" % (st, x, sd), st, UW, x, sd, stack_over=go, **kw))
    if "tn" in groups:
        for sc in SCEN[:3]:
            for sd in SEEDS:
                out.append(J("tn|%s|%d" % (sc, sd), "OP-LB-NBIOT", sc, 1.0, sd, barring="ac", stack_over=dict(coexistence="cochannel")))
    return out


def work(j):
    from ntnsim import cellsim as CS, lorasim as LS
    t = time.time()
    kw = {k: v for k, v in j["kw"].items() if v is not None}
    try:
        if j["stack"] in CELL:
            r = CS.run(j["stack"], j["scenario"], j["scale"], seed=j["seed"], cache_dir="/tmp/tlcache", **kw)
        else:
            r = LS.run(j["stack"], j["scenario"], j["scale"], seed=j["seed"], cache_dir="/tmp/tlcache", **kw)
        r.pop("trace", None)
        r["lat_hist"] = [round(x, 9) for x in r["lat_hist"]]
    except Exception as e:                              # noqa: BLE001
        import traceback
        r = dict(error=repr(e), tb=traceback.format_exc()[-1500:])
    r.update(tag=j["tag"], job=j["kw"], wall_s=round(time.time() - t, 1))
    CS._LIBRARY.clear(); LS._LIBRARY.clear()
    return r


if __name__ == "__main__":
    outp = sys.argv[1]
    groups = sys.argv[2].split(",") if len(sys.argv) > 2 else ["scen", "sens", "dls", "retx", "swp", "phase", "tn"]
    nw = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    done = set()
    if os.path.exists(outp):
        for line in open(outp):
            r = json.loads(line)
            if "error" not in r:
                done.add(r["tag"])
    todo = [j for j in jobs(groups) if j["tag"] not in done]
    # long jobs first so the two workers finish together
    todo.sort(key=lambda j: -(j["scale"] * (5 if j["scenario"] == "disaster_urban" else 1)))
    print("jobs", len(todo), flush=True)
    with open(outp, "a") as f, Pool(nw, maxtasksperchild=20) as pool:
        for i, r in enumerate(pool.imap_unordered(work, todo)):
            f.write(json.dumps(r) + "\n"); f.flush()
            print(i, r["tag"], r.get("wall_s"), r.get("error", ""), round(r.get("pdr_deadline") or 0, 4), flush=True)
