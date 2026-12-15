"""Chronological LR-FHSS and LoRa cell simulator (v2.1): Python driver for csrc/lorasim.c.

Same timeline, message stream, estimand and weights as cellsim.py. The link
library holds, per 1-degree elevation bin, independent device realisations:
received uplink power (path loss, beam offset, clutter and shadowing), the
Rician K-factor of the link and the long-term SNR of both acknowledgement
windows (one beam azimuth per device for both). Interference is not drawn
from a pool: every interferer is an actual transmission of the same run.
"""
import ctypes
import hashlib
import json
import math
import os
import subprocess

from . import downlink as DL
from . import energy as E
from . import phy as P
from .cellsim import _arr, footprint_cdf, site_share, timeline_inputs, lat_summary, DP, IP, LH_N
from .engine import Case
from .rng import Rng

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(_HERE, "csrc", "lorasim.c")
_LIB = None
CAUSES = ["ok", "snr", "doppler", "collision", "no_coverage", "blocked", "expired", "dl", "blanked"]


class Cfg(ctypes.Structure):
    _fields_ = [("n_steps", ctypes.c_int), ("dt", ctypes.c_double),
                ("lam1", DP), ("rtt", DP), ("cend", DP), ("wgt", DP), ("ebin", IP), ("dop_ok", IP),
                ("wait_off", IP), ("wait_val", DP),
                ("n_bins", ctypes.c_int), ("bin_off", IP),
                ("r_p", DP), ("r_k", DP), ("r_snr1", DP), ("r_snr2", DP), ("n0_bin", DP),
                ("nh", ctypes.c_int), ("nf", ctypes.c_int), ("need", ctypes.c_int), ("n_grids", ctypes.c_int),
                ("grid", ctypes.c_int), ("th", ctypes.c_double), ("tf", ctypes.c_double), ("t_last", ctypes.c_double),
                ("snr_req", ctypes.c_double), ("obw_db", ctypes.c_double), ("capture_db", ctypes.c_double),
                ("t0", ctypes.c_double), ("t1", ctypes.c_double), ("win_lo", ctypes.c_double), ("win_hi", ctypes.c_double),
                ("deadline", ctypes.c_double), ("coh", ctypes.c_double), ("gd_ul", ctypes.c_double),
                ("confirmed", ctypes.c_int), ("nbtrans", ctypes.c_int), ("half_duplex", ctypes.c_int),
                ("used", ctypes.c_int * 2), ("delay", ctypes.c_double * 2), ("t_ack", ctypes.c_double * 2),
                ("ack_req", ctypes.c_double * 2), ("w_det", ctypes.c_double * 2),
                ("off_t", ctypes.c_double), ("rto_lo", ctypes.c_double), ("rto_hi", ctypes.c_double),
                ("i_tx", ctypes.c_double), ("i_rx", ctypes.c_double), ("e_fix", ctypes.c_double),
                ("scale", ctypes.c_double), ("seed", ctypes.c_uint64),
                ("fp", ctypes.c_int), ("fp_cdf", DP), ("probe_q", ctypes.c_double), ("lam_probe", DP),
                ("other_o", ctypes.c_double), ("copies", ctypes.c_int), ("cp_gap", ctypes.c_double),
                ("duty", ctypes.c_double * 2), ("duty_mode", ctypes.c_int), ("duty_T", ctypes.c_double),
                ("v22", ctypes.c_int)]


class Out(ctypes.Structure):
    _fields_ = [(n, ctypes.c_double) for n in ("W", "W_ok", "W_del", "W_conf", "W_conf_ok", "W_e", "W_lat", "W_tx")] + \
               [("W_cause", ctypes.c_double * 9)] + \
               [(n, ctypes.c_double) for n in ("n_arr", "n_counted", "n_tx", "n_rx", "n_ack", "n_ack_rx1", "n_noack",
                                               "n_blank_el", "n_el", "ack_busy", "unfinished")] + \
               [("rate_hist", ctypes.c_double * 64)] + \
               [("n_duty_block", ctypes.c_double), ("n_other_tx", ctypes.c_double), ("lat_hist", DP),
                ("ack_log", DP), ("ack_log_cap", ctypes.c_double), ("n_ack_log", ctypes.c_double),
                ("n_ack_nocontact", ctypes.c_double), ("n_fail_joint", ctypes.c_double), ("n_ack_late_contact", ctypes.c_double)]


def _lib():
    global _LIB
    if _LIB is None:
        h = hashlib.sha1(open(_SRC, "rb").read()).hexdigest()[:10]
        so = os.path.join(_HERE, "csrc", "liblorasim_%s.so" % h)
        if not os.path.exists(so):
            subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", so, _SRC, "-lm"])
        _LIB = ctypes.CDLL(so)
        _LIB.lorasim_run.argtypes = [ctypes.POINTER(Cfg), ctypes.POINTER(Out)]
    return _LIB


_LIBRARY, _TLI = {}, {}


def link_library(case, n_per_bin=400, seed=None):
    seed = case.g["seed"] if seed is None else seed
    key = json.dumps([case.stack_key, case.scen_key, case.st, {k: v for k, v in case.sc.items() if k != "load_scale"},
                      {k: v for k, v in case.g.items() if k not in ("seed", "n_mc")}, n_per_bin, seed],
                     sort_keys=True, default=str)
    if key in _LIBRARY:
        return _LIBRARY[key]
    cdir = os.environ.get("NTNSIM_LIB_CACHE")
    path = os.path.join(cdir, "%s_%s.pkl" % (__name__.split(".")[-1], hashlib.sha1(key.encode()).hexdigest()[:16])) if cdir else None
    if path and os.path.exists(path):
        import pickle
        with open(path, "rb") as fh:
            _LIBRARY[key] = pickle.load(fh)
        return _LIBRARY[key]
    rng, rng_dl = Rng(seed + 21), Rng(seed + 22)
    g, wins = case.g, case.ack_win
    bins = []
    for b in range(81):
        el = 10.0 + b
        recs = []
        for _ in range(n_per_bin):
            p, los, off = case.rx_power_dbm(el, rng)
            s = dict(el=el, p=p, los=los, off=off)
            phi = rng_dl.random() * 2 * math.pi
            recs.append(dict(p=p, k=g["fade_k_los_db"] if los else g["fade_k_nlos_db"],
                             snr1=case.dl_snr_lt(s, phi, wins[0]["eirp"], wins[0]["f"]),
                             snr2=case.dl_snr_lt(s, phi, wins[1]["eirp"], wins[1]["f"])))
        bins.append(recs)
    _LIBRARY[key] = bins
    if path:
        import pickle
        os.makedirs(cdir, exist_ok=True)
        tmp = "%s.%d.tmp" % (path, os.getpid())         # per-process temporary name: parallel runs may build the same library
        with open(tmp, "wb") as fh:
            pickle.dump(bins, fh)
        os.replace(tmp, path)
    return bins


def run(stack, scen, scale, seed=None, confirmed=False, nbtrans=1, stack_over=None, scen_over=None, g_over=None,
        cache_dir=None, n_per_bin=400, warm_s=3600.0, capture_db=None, lib_seed=None, const_rate=None, probe_q=None,
        duty_mode="hour", ack_log=0, v22=True):
    """const_rate (packets/s): verification mode with a constant Poisson stream, one long contact, no
    deadline and estimand weights 1 (for comparison with closed-form collision models).
    duty_mode: 'hour' (transmitter on-time in any one-hour window within the limit, ETSI EN 300 220) or
    'offtime' (an off-time of T(1/d - 1) after each acknowledgement, as LoRaWAN stacks implement it)."""
    so = dict(scen_over or {}, load_scale=1.0)
    go = dict(g_over or {})
    if seed is not None:
        go["seed"] = seed
    case = Case(stack, scen, stack_over=stack_over, scen_over=so, g_over=go, cache_dir=cache_dir)
    st, sc, g = case.st, case.sc, case.g
    assert case.tech in ("LRFHSS", "LORA")
    copies = int(st.get("copies", 1))
    assert not (confirmed and copies > 1), "blind copies are modelled for unconfirmed uplinks"
    tk = json.dumps([stack, scen, stack_over, so, {k: v for k, v in go.items() if k not in ("seed", "n_mc")}],
                    sort_keys=True, default=str)
    if tk not in _TLI:
        T = timeline_inputs(case)
        tl = case.tl
        acq = g["lrfhss_acq_hz"]
        dop = []
        for j in range(T["n"]):
            if not tl["vis"][j]:
                dop.append(0); continue
            fdr = -case.f * tl["rra"][j] / 299792.458
            off = abs(-case.f * tl["rr_kms"][j] / 299792.458) + g["osc_ppm"] * 1e-6 * case.f
            if case.tech == "LORA":
                dop.append(int(P.lora_doppler_ok(st["sf"], 125e3, off, fdr)))
            else:
                dop.append(int(P.lrfhss_doppler_ok(fdr) and (acq is None or off <= acq)))
        T["dop"] = dop
        _TLI[tk] = T
    T = _TLI[tk]
    if const_rate is not None:
        n = T["n"]
        T = dict(T, lam1=[const_rate] * n, cend=[n * T["dt"]] * n, wgt=[1.0] * n, woff=list(range(n + 1)),
                 wval=[0.0] * n, dop=[1] * n, f_ok=1.0, f_exp=0.0, f_lost=0.0, hi=T["lo"] + 3600.0)
        scale = 1.0
    lib = link_library(case, n_per_bin, g["seed"] if lib_seed is None else lib_seed)
    recs = [r for b in lib for r in b]
    boff = [0]
    for b in lib:
        boff.append(boff[-1] + len(b))
    if case.tech == "LORA":       # one element of the packet's airtime on one of the channels
        fr = dict(nh=1, nf=0, need=0, C=int(st["channels"]), grid=int(st["channels"]), t_last_s=0.0,
                  snr_req_db=case.snr_req)
        th, tf, obw = case.toa, 0.0, 125e3
    else:
        fr = case.frame
        th, tf, obw = P.LRFHSS_TH_S, P.LRFHSS_TF_S, P.LRFHSS_OBW_HZ
    dev = E.DEVICES[st["device"]]
    wins = case.ack_win
    dcl = st.get("duty_cycle_limit")
    keep = []

    def K(vals, typ=ctypes.c_double):
        a = _arr(vals, typ); keep.append(a); return ctypes.cast(a, ctypes.POINTER(typ))
    cfg = Cfg()
    cfg.n_steps, cfg.dt = T["n"], T["dt"]
    # the Monte Carlo rate of @eq:rate counts copies and other networks; here both are actual transmissions
    div = (1.0 + float(st.get("other_networks_load") or 0.0)) * copies
    cfg.lam1, cfg.rtt, cfg.cend, cfg.wgt = K([x / div for x in T["lam1"]]), K(T["rtt"]), K(T["cend"]), K(T["wgt"])
    cfg.ebin, cfg.dop_ok = K(T["ebin"], ctypes.c_int), K(T["dop"], ctypes.c_int)
    cfg.wait_off, cfg.wait_val = K(T["woff"], ctypes.c_int), K(T["wval"])
    cfg.n_bins, cfg.bin_off = len(lib), K(boff, ctypes.c_int)
    cfg.r_p, cfg.r_k = K([r["p"] for r in recs]), K([r["k"] for r in recs])
    cfg.r_snr1, cfg.r_snr2 = K([r["snr1"] for r in recs]), K([r["snr2"] for r in recs])
    cfg.n0_bin = K([case.n0_eff(10.0 + b) for b in range(81)])
    cfg.nh, cfg.nf, cfg.need = fr["nh"], fr["nf"], fr["need"]
    cfg.n_grids, cfg.grid = fr["C"] // fr["grid"], fr["grid"]
    cfg.th, cfg.tf, cfg.t_last = th, tf, fr["t_last_s"]
    cfg.snr_req, cfg.obw_db = fr["snr_req_db"], 10 * math.log10(obw)
    cfg.capture_db = g["capture_db"] if capture_db is None else capture_db
    dl = sc["deadline_s"] if const_rate is None else 1e9
    cfg.t0, cfg.t1 = T["lo"] - warm_s, (T["hi"] + dl + 60.0) if const_rate is None else T["hi"] + 60.0
    cfg.win_lo, cfg.win_hi, cfg.deadline = T["lo"], T["hi"], dl
    cfg.coh = max(g["coh_s"], 1e-3)
    cfg.gd_ul = g["ground_delay_s"] if st.get("payload") == "regenerative" else -1.0
    cfg.confirmed, cfg.nbtrans, cfg.half_duplex = int(confirmed), int(nbtrans), int(case.half_duplex)
    for w in range(2):
        cfg.used[w] = int(wins[w]["used"]); cfg.delay[w] = wins[w]["delay"]; cfg.t_ack[w] = wins[w]["t"]
        cfg.ack_req[w] = P.LORA_SNR_DB[wins[w]["sf"]]
        cfg.w_det[w] = g["rx_window_symbols"] * P.lora_symbol_s(wins[w]["sf"])
    cfg.off_t = case.toa / dcl if dcl else 0.0
    cfg.rto_lo, cfg.rto_hi = 1.0, 3.0
    cfg.i_tx, cfg.i_rx = E.tx_ma(dev, st["ptx_dbm"]), dev["rx_ma"]
    cfg.e_fix = dev["mcu_ma"] * dev["mcu_s"] + (dev["gnss_ma"] * dev["gnss_hot_s"] if sc["gnss_per_msg"] else 0.0)
    cfg.scale, cfg.seed = scale, g["seed"]
    if case.ant.kind != "multibeam" and const_rate is None:
        cfg.fp, cfg.fp_cdf, cfg.probe_q, cfg.lam_probe = 1, K(footprint_cdf(case)), site_share(case, probe_q), K([x / div for x in T["lamp"]])
    cfg.other_o = float(st.get("other_networks_load") or 0.0) if const_rate is None else 0.0
    cfg.copies, cfg.cp_gap = copies, case.toa + case.gap
    for w in range(2):
        cfg.duty[w] = wins[w]["duty"] if (wins[w]["used"] and wins[w]["duty"]) else 0.0
    cfg.duty_mode, cfg.duty_T = {"hour": 0, "offtime": 1}[duty_mode], 3600.0
    cfg.v22 = int(v22)
    out = Out()
    lh = (ctypes.c_double * LH_N)(); out.lat_hist = ctypes.cast(lh, DP)
    if ack_log:
        al = (ctypes.c_double * (3 * ack_log))(); out.ack_log, out.ack_log_cap = ctypes.cast(al, DP), float(ack_log)
    _lib().lorasim_run(ctypes.byref(cfg), ctypes.byref(out))
    W = out.W or 1.0
    f_ok = T["f_ok"]
    v = dev["v"] / 1000.0
    nd45 = case.devices_in_cell(45.0)[0] * scale
    area45 = case.cell_area(45.0)
    hist = list(out.rate_hist)
    n_h = sum(hist)
    cum, q = 0.0, {}
    for i, x in enumerate(hist):
        cum += x
        for p_ in (0.5, 0.9, 0.99):
            if p_ not in q and n_h and cum / n_h >= p_:
                q[p_] = 4 * (i + 1)
    return dict(stack=stack, scenario=scen, scale=scale, seed=g["seed"], confirmed=confirmed, nbtrans=nbtrans,
                devices_in_cell_at_45=nd45, cell_area_km2_at_45=area45, devices_per_km2=nd45 / area45,
                pdr_deadline=f_ok * out.W_ok / W, pdr=f_ok * out.W_del / W,
                pdr_deadline_confirmed=(f_ok * out.W_conf / W) if confirmed else None,
                latency_mean_s=(out.W_lat / out.W_del) if out.W_del else None,
                energy_per_msg_j=f_ok * v * out.W_e / W, tx_per_msg=out.W_tx / W,
                causes={k: f_ok * out.W_cause[i] / W + (T["f_exp"] if k == "expired" else T["f_lost"] if k == "no_coverage" else 0.0)
                        for i, k in enumerate(CAUSES)},
                n_arrivals=out.n_arr, n_counted=out.n_counted, transmissions=out.n_tx, received=out.n_rx,
                acks=out.n_ack, acks_rx1=out.n_ack_rx1, no_ack_slot=out.n_noack, blanked_elements=out.n_blank_el,
                ack_tx_busy_s=out.ack_busy, unfinished=out.unfinished, lost_frac=T["f_lost"],
                expired_frac=T["f_exp"],
                offered_rate_pkts_s_upper_q={str(k): v_ for k, v_ in q.items()}, capture_db=cfg.capture_db,
                acks_refused_by_duty=out.n_duty_block, other_network_tx=out.n_other_tx, duty_mode=duty_mode,
                acks_skipped_contact=out.n_ack_nocontact, failures_joint=out.n_fail_joint,
                acks_past_contact=out.n_ack_late_contact, model_v22=bool(v22),
                lat_hist=[f_ok * x / W for x in lh],
                ack_log=[tuple(al[3 * i:3 * i + 3]) for i in range(int(out.n_ack_log))] if ack_log else None,
                **{k: lat_summary(list(lh), 1.0)[k2] for k, k2 in (("latency_p50_s", "p50"), ("latency_p95_s", "p95"))})
