"""Chronological NB-IoT / LTE-M cell simulator (v2.0): Python driver.

The event engine is ntnsim/csrc/cellsim.c (compiled on first use). This module
prepares its inputs from a Case and returns results in the format of the
stationary engine where the quantities are the same:

* timeline: per 10 s step the message rate offered to the cell at load scale
  1 (release profile of the executed device schedules, as in the stationary
  engine), round trip, Doppler rate, contact end and the waits of the
  schedule records that start in the step;
* link library: per 1-degree elevation bin, R independent device realisations
  (uplink C/N0 and configuration, downlink SNR with co-channel beams, initial
  coverage level, preamble detectability per level, grant and final-message
  configurations with their re-send escalation). The library does not depend
  on load, so a bisection over load reuses it;
* estimand: on-time delivery of a message of a device at the reference site,
  i.e. the stationary engine's pdr_deadline. Messages starting in step j are
  weighted by 1 / (devices in the cell at step j), which turns the cell's
  message stream back into one device's message stream; lost and expired
  schedule records count as failures.
"""
import ctypes
import hashlib
import json
import math
import os
import subprocess

from . import downlink as DL
from . import energy as E
from . import nbiot as NB
from . import phy as P
from .engine import Case, _gnss_s, _prach_reps
from .rng import Rng

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(_HERE, "csrc", "cellsim.c")
_LIB = None
NL, NRAR, NESC, NG = 3, 13, 8, 6
CAUSES = ["ok", "snr", "doppler", "collision", "no_coverage", "blocked", "expired", "dl", "acquisition"]


def _lib():
    global _LIB
    if _LIB is None:
        h = hashlib.sha1(open(_SRC, "rb").read()).hexdigest()[:10]
        so = os.path.join(_HERE, "csrc", "libcellsim_%s.so" % h)
        if not os.path.exists(so):
            tmp = "%s.%d.tmp" % (so, os.getpid())
            subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", tmp, _SRC, "-lm"])
            os.replace(tmp, so)
        _LIB = ctypes.CDLL(so)
        _LIB.cellsim_run.argtypes = [ctypes.POINTER(Cfg), ctypes.POINTER(Out)]
    return _LIB


DP, IP = ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)


class Cfg(ctypes.Structure):
    _fields_ = [("n_steps", ctypes.c_int), ("dt", ctypes.c_double),
                ("lam1", DP), ("rtt", DP), ("fdr", DP), ("cend", DP), ("wgt", DP), ("ebin", IP),
                ("wait_off", IP), ("wait_val", DP),
                ("n_bins", ctypes.c_int), ("bin_off", IP),
                ("r_acq", IP), ("r_l0", IP), ("r_det", IP), ("r_ulok", IP), ("r_ulwhy", IP), ("r_ntb", IP),
                ("r_units", IP),
                ("r_cn0", DP), ("r_k", DP), ("r_req", DP), ("r_ttb", DP), ("r_scs", DP), ("r_snrdl", DP),
                ("r_dci_sf", DP), ("r_dci_req", DP), ("r_fin_sf", DP), ("r_fin_req", DP),
                ("n_esc", ctypes.c_int),
                ("t0", ctypes.c_double), ("t1", ctypes.c_double), ("win_lo", ctypes.c_double),
                ("win_hi", ctypes.c_double), ("deadline", ctypes.c_double), ("pre_s", ctypes.c_double),
                ("gd", ctypes.c_double),
                ("L", ctypes.c_int), ("reps", ctypes.c_int * NL), ("period", ctypes.c_double * NL),
                ("npre", ctypes.c_int * NL), ("ra_win", ctypes.c_double * NL), ("cr_timer", ctypes.c_double * NL),
                ("ctrl_s", ctypes.c_double * NL), ("rar_nmax", ctypes.c_int * NL),
                ("rar_sf", ctypes.c_double * (NL * NRAR)), ("rar_req", ctypes.c_double * (NL * NRAR)),
                ("preamble_s", ctypes.c_double), ("backoff_s", ctypes.c_double), ("rach_max", ctypes.c_int),
                ("ce_attempts", ctypes.c_int), ("harq_max", ctypes.c_int),
                ("harq_proc", ctypes.c_double), ("coh", ctypes.c_double), ("avail", ctypes.c_double),
                ("gap", ctypes.c_double), ("ul_units", ctypes.c_int), ("ul_dil", ctypes.c_double),
                ("f_hz", ctypes.c_double), ("resid_ppm", ctypes.c_double), ("precomp_s", ctypes.c_double),
                ("max_fo_frac", ctypes.c_double),
                ("i_idle", ctypes.c_double), ("i_rx", ctypes.c_double), ("i_tx", ctypes.c_double),
                ("q0", ctypes.c_double), ("setup_extra", ctypes.c_double), ("inact_s", ctypes.c_double),
                ("rai", ctypes.c_int), ("edt", ctypes.c_int),
                ("bar_mode", ctypes.c_int), ("bar_step", ctypes.c_double), ("bar_T", ctypes.c_double),
                ("bar_hi", ctypes.c_double), ("bar_lo", ctypes.c_double), ("late_hi", ctypes.c_double),
                ("ul_hi", ctypes.c_double), ("bar_retry_s", ctypes.c_double), ("coll_hi", ctypes.c_double),
                ("coll_lo", ctypes.c_double), ("bar_restrict", ctypes.c_int),
                ("scale", ctypes.c_double), ("seed", ctypes.c_uint64), ("trace", ctypes.c_int),
                ("fp", ctypes.c_int), ("fp_cdf", DP), ("probe_q", ctypes.c_double), ("lam_probe", DP),
                # v2.2
                ("ra_off", ctypes.c_double * NL), ("pre_dur", ctypes.c_double * NL), ("pd_T", ctypes.c_double * NL),
                ("msg3_k0", ctypes.c_double), ("lvl_grant", ctypes.c_int),
                ("g_n", ctypes.c_int * NL), ("g_ttb", ctypes.c_double * (NL * NG)), ("g_req", ctypes.c_double * (NL * NG)),
                ("g_units", ctypes.c_int * (NL * NG)),
                ("bar_obs", ctypes.c_int), ("bi_rule", ctypes.c_int), ("cr_on_success", ctypes.c_int),
                ("msg3_dmax", ctypes.c_double), ("rar_defer", ctypes.c_int)]


class Out(ctypes.Structure):
    _fields_ = [(n, ctypes.c_double) for n in ("W", "W_ok", "W_del", "W_conf", "W_e", "W_lat")] + \
               [("W_cause", ctypes.c_double * 9)] + \
               [(n, ctypes.c_double * NL) for n in ("W_lvl", "W_lvl_ok", "W_lvl_blk")] + \
               [(n, ctypes.c_double) for n in ("n_arr", "n_counted", "n_occ_used", "n_pre", "n_coll", "n_pdu",
                                               "n_late", "n_bar_ev", "n_defer", "dl_busy", "ul_busy",
                                               "max_dl_wait", "dl_jobs", "inversions", "n_grant", "n_grant_tx",
                                               "n_fin")] + \
               [("bar_mean", ctypes.c_double * NL), ("t_ctrl", ctypes.c_double)] + \
               [(n, ctypes.c_double) for n in ("unfinished", "viol_fifo", "viol_win", "coll_exp", "coll_obs")] + \
               [(n, DP) for n in ("tr_arr", "tr_dl", "tr_late", "tr_ok", "tr_bar", "tr_w")] + [("lat_hist", DP)] + \
               [(n, ctypes.c_double) for n in ("n_cr_exp", "n_stale_fin", "n_stale_grant", "n_stale_pre", "n_dup_ul",
                                               "n_notx", "n_ul_full", "viol_cr", "viol_open")] + \
               [("ev_log", DP), ("ev_cap", ctypes.c_double), ("n_ev", ctypes.c_double), ("n_rar_defer", ctypes.c_double)]

LH_N = 2400
LH_PER_DECADE = 400.0


def lat_edges():
    """Upper edges (s) of the latency histogram bins of both chronological simulators (v2.2: 400 per decade)."""
    return [0.01] + [10 ** ((b) / LH_PER_DECADE - 2.0) for b in range(1, LH_N)]


def lat_summary(hist, scale_):
    """Fractions of all messages delivered within x (CDF points) and percentiles of the delivered latency."""
    tot = sum(hist)
    e = lat_edges()
    cdf, c = [], 0.0
    for i, x in enumerate(hist):
        c += x
        cdf.append(c * scale_)
    def pct(q):
        """Quantile with log-linear interpolation inside its bin (bin width 0.58 %)."""
        if not tot:
            return None
        c = 0.0
        for i, x in enumerate(hist):
            if x > 0 and c + x >= q * tot:
                lo = e[i - 1] if i > 0 else e[0] / 10 ** (1 / LH_PER_DECADE)
                f = (q * tot - c) / x
                return lo * (e[i] / lo) ** f
            c += x
        return e[-1]
    return dict(edges=e, cdf=cdf, p50=pct(0.5), p95=pct(0.95))


def _arr(vals, typ=ctypes.c_double):
    a = (typ * max(1, len(vals)))(*vals)
    return a


# ---------------------------------------------------------------------- link library
def link_record(case, s, rng, rng_dl, rng_fz):
    """One device realisation at elevation s['el'] (pass 2a of txn.run_cellular_dl, without the
    stationary pre-simulations; the Doppler check is applied per step in the event engine)."""
    st, g, tech = case.st, case.g, case.tech
    c = P.CELLULAR[tech]
    rach = case.rach
    L = len(rach["ce"])
    req_floor = case.required_cn0()
    bm, mg = case.dl_beta, g["la_margin_db"]
    retx = g["dl_retx_max"]
    cn0_lt = s["p"] - case.n0_eff(s["el"])
    k = g["fade_k_los_db"] if s["los"] else g["fade_k_nlos_db"]
    snr_dl = case.dl_snr_lt(s, rng_dl.random() * 2 * math.pi)
    l_dl = DL.dl_level(snr_dl, bm, case.dl_floor)
    rec = dict(acq=0, l0=0, det=0, ulok=0, ulwhy=1, ntb=1, units=1, cn0=cn0_lt, k=k, req=0.0, ttb=0.0, scs=15000.0,
               snrdl=snr_dl, dci=[(0.0, 99.0)] * (retx + 1), fin=[(0.0, 99.0)] * (retx + 1))
    if l_dl is None:
        return rec
    ul_ok, t_tb, n_tb, req, b_hz, scs = True, 0.0, 1, 0.0, 3750.0, 15000.0
    if case.front:
        cfg = NB.select(case.front, cn0_lt - g["la_margin_db"])
        if cfg is None:
            ul_ok = False
        else:
            scs = 3750.0 if cfg["alloc"] == "1x3.75k" else 15000.0
            b_hz, req, t_tb, n_tb = cfg["b_hz"], cfg["cn0_req_dbhz"], cfg["tb_airtime_s"], cfg["n_tb"]
    else:
        r = P.cellular_rate_bps(tech, cn0_lt)
        if r is None:
            ul_ok = False
        else:
            _, t_air, b_hz = P.cellular_resource_hz_s(tech, r, case.bits)
            req, scs, t_tb, n_tb = c["ebn0_db"] + 10 * math.log10(r), 15000.0, t_air, 1
    need = _prach_reps(cn0_lt - req_floor)
    l0 = min(l_dl, L - 1)
    if g.get("ce_select", "measured") != "measured":
        ce_ul = next(i for i, lv in enumerate(rach["ce"]) if lv["reps"] >= need or i == L - 1)
        l0 = min(max(l_dl, ce_ul), L - 1)
    det = sum(1 << l for l in range(L) if rach["ce"][l]["reps"] >= need)
    dci = DL.message_config(tech, 0, snr_dl, bm, mg, case.dl_floor, l0)
    fin = (DL.message_config(tech, DL.FINAL_BITS, snr_dl, bm, mg, case.dl_floor, l0)
           or DL.message_config(tech, DL.FINAL_BITS, snr_dl, bm, mg, case.dl_floor, L - 1))
    if dci is None or fin is None:
        return rec
    unit = 3750.0 if tech == "NBIOT" else 180000.0
    rec.update(acq=1, l0=l0, det=det, ulok=int(ul_ok), ulwhy=1, ntb=n_tb, units=max(1, int(round(b_hz / unit))),
               req=req, ttb=t_tb, scs=scs,
               dci=[DL.escalate(tech, dci, kk, bm) for kk in range(retx + 1)],
               fin=[DL.escalate(tech, fin, kk, bm) for kk in range(retx + 1)])
    return rec


_LIBRARY = {}


def link_library(case, n_per_bin=1600, seed=None):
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
    rng, rng_dl, rng_fz = Rng(seed + 11), Rng(seed + 12), Rng(seed + 13)
    bins = []
    for b in range(81):
        el = 10.0 + b
        recs = []
        for _ in range(n_per_bin):
            p, los, off = case.rx_power_dbm(el, rng)
            recs.append(link_record(case, dict(el=el, p=p, los=los, off=off), rng, rng_dl, rng_fz))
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


# ---------------------------------------------------------------------- timeline
def timeline_inputs(case):
    tl, dt, T = case.tl, case.tl["dt"], case.sc["interval_s"]
    n = len(tl["t"])
    base_case = case
    grid = case.schedule_grid()
    waits = [[] for _ in range(n)]
    lo, hi = case.a0 * dt, (case.a0 + case.n_arr) * dt
    cnt = dict(ok=0, expired=0, lost=0)
    for recs in grid:
        for gt, stt, st0 in recs:
            if stt == "ok":
                waits[int(st0 // dt)].append(st0 - gt)
            if lo <= gt < hi:
                cnt[stt] += 1
    tot = max(1, sum(cnt.values()))
    lam1, rtt, fdr, cend, wgt, ebin, lamp = [], [], [], [], [], [], []
    broad = case.ant.kind != "multibeam"
    prof = case.profile() if case.g["traffic_model"] == "event" else None
    for j in range(n):
        el = tl["el"][j]
        vis = tl["vis"][j]
        rtt.append(case.rtt_s(max(el, 10.0)) if vis else case.rtt_s(90.0))
        fdr.append(-case.f * tl["rra"][j] / 299792.458 if vis else 0.0)
        cend.append((tl["pass_end"][j] + 1) * dt if vis else j * dt)
        ebin.append(min(80, max(0, int(round(el)) - 10)) if vis else 0)
        if broad and vis:
            # v2.1: the footprint's devices transmit at the smoothed rate at every visible step; the counted
            # probes at the reference site follow its own release profile m_j
            nd = case.devices_in_cell(el)[0]
            lam1.append(case.msg_rate(el, j))
            lamp.append(lam1[-1] * prof["m"][j] / prof["m_bar"] if prof and prof["m_bar"] > 0 else lam1[-1])
            wgt.append(1.0 / nd if nd > 0 else 0.0)
        elif vis and waits[j]:
            nd = case.devices_in_cell(el)[0]
            lam1.append(case.msg_rate(el, j)); lamp.append(lam1[-1])
            wgt.append(1.0 / nd if nd > 0 else 0.0)
        else:
            lam1.append(0.0); wgt.append(0.0); lamp.append(0.0)
    woff, wval = [0], []
    for j in range(n):
        wval.extend(waits[j]); woff.append(len(wval))
    return dict(n=n, dt=dt, lam1=lam1, lamp=lamp, rtt=rtt, fdr=fdr, cend=cend, wgt=wgt, ebin=ebin, woff=woff, wval=wval,
                lo=lo, hi=hi, f_ok=cnt["ok"] / tot, f_exp=cnt["expired"] / tot, f_lost=cnt["lost"] / tot)


_TLI = {}


def site_share(case, probe_q=None):
    """v2.1: share of a broad footprint's devices at the reference site. They are the counted probes and follow
    the site's own release profile; the other devices of the footprint, whose contacts start at other times,
    transmit at the smoothed rate. probe_q overrides the share (validation uses 1)."""
    if probe_q is not None:
        return probe_q
    sc = case.sc
    a = case.cell_area(45.0)
    loc = sc["local_density_km2"] * min(sc["local_area_km2"], a)
    return loc / (loc + sc["background_density_km2"] * a)


def footprint_cdf(case, n=20000, seed=97):
    """CDF over the 81 one-degree elevation bins of devices spread uniformly in area over a broad footprint above
    the elevation mask (the population of a broad-beam cell), as in the interference pool of the Monte Carlo model."""
    from . import geometry as G
    rng = Rng(seed)
    psi_max = G.central_angle_rad(case.h, case.g["elev_mask_deg"])
    cnt = [0] * 81
    for _ in range(n):
        cpsi = 1 - rng.random() * (1 - math.cos(psi_max))
        e = G.elev_from_central_angle_deg(case.h, math.acos(cpsi))
        cnt[min(80, max(0, int(round(max(e, 10.0))) - 10))] += 1
    cdf, c = [], 0
    for x in cnt:
        c += x; cdf.append(c / n)
    return cdf


# ---------------------------------------------------------------------- run
def run(stack, scen, scale, seed=None, stack_over=None, scen_over=None, g_over=None, cache_dir=None,
        n_per_bin=1600, barring="ac", bar_T=5.12, bar_hi=0.9, bar_lo=0.6, late_hi=0.05, ul_hi=0.9,
        bar_retry_s=16.0, coll_hi=0.6, coll_lo=0.45, bar_restrict=True, warm_s=3600.0, trace=False, lib_seed=None,
        probe_q=None, v22=True, bar_obs=True, lvl_grant=True, bi_rule=True, cr_on_success=True, ev_log=0,
        align=True, ra_offset=True, rar_defer=True, msg3_dmax=None):
    """One chronological run at `scale` x the scenario's density. barring: 'none' or 'ac'."""
    so = dict(scen_over or {}, load_scale=1.0)
    go = dict(g_over or {})
    if seed is not None:
        go["seed"] = seed
    case = Case(stack, scen, stack_over=stack_over, scen_over=so, g_over=go, cache_dir=cache_dir)
    st, sc, g, tech = case.st, case.sc, case.g, case.tech
    assert tech in ("NBIOT", "LTEM")
    tk = json.dumps([stack, scen, stack_over, so, {k: v for k, v in go.items() if k not in ("seed", "n_mc")}],
                    sort_keys=True, default=str)
    if tk not in _TLI:
        _TLI[tk] = timeline_inputs(case)
    T = _TLI[tk]
    lib = link_library(case, n_per_bin, g["seed"] if lib_seed is None else lib_seed)
    recs = [r for b in lib for r in b]
    boff = [0]
    for b in lib:
        boff.append(boff[-1] + len(b))
    retx = g["dl_retx_max"]
    ne = retx + 1
    rach = case.rach
    L = len(rach["ce"])
    dev = E.DEVICES[st["device"]]
    gnss = _gnss_s(case, st["device"])
    i_tx = E.tx_ma(dev, st["ptx_dbm"])
    c = P.CELLULAR[tech]
    unit = 3750.0 if tech == "NBIOT" else 180000.0
    av = DL.TECH[tech]["avail"]
    keep = []

    def K(vals, typ=ctypes.c_double):
        a = _arr(vals, typ); keep.append(a); return ctypes.cast(a, ctypes.POINTER(typ))
    cfg = Cfg()
    cfg.n_steps, cfg.dt = T["n"], T["dt"]
    cfg.lam1, cfg.rtt, cfg.fdr, cfg.cend, cfg.wgt = K(T["lam1"]), K(T["rtt"]), K(T["fdr"]), K(T["cend"]), K(T["wgt"])
    cfg.ebin, cfg.wait_off, cfg.wait_val = K(T["ebin"], ctypes.c_int), K(T["woff"], ctypes.c_int), K(T["wval"])
    cfg.n_bins, cfg.bin_off = len(lib), K(boff, ctypes.c_int)
    for f in ("acq", "l0", "det", "ulok", "ulwhy", "ntb", "units"):
        setattr(cfg, "r_" + f, K([int(r[f]) for r in recs], ctypes.c_int))
    for f in ("cn0", "k", "req", "ttb", "scs", "snrdl"):
        setattr(cfg, "r_" + f, K([float(r[f]) for r in recs]))
    cfg.r_dci_sf = K([float(x[0]) for r in recs for x in r["dci"]])
    cfg.r_dci_req = K([float(x[1]) for r in recs for x in r["dci"]])
    cfg.r_fin_sf = K([float(x[0]) for r in recs for x in r["fin"]])
    cfg.r_fin_req = K([float(x[1]) for r in recs for x in r["fin"]])
    cfg.n_esc = ne
    dl = sc["deadline_s"]
    cfg.t0, cfg.t1 = T["lo"] - warm_s, T["hi"] + dl + 60.0
    cfg.win_lo, cfg.win_hi, cfg.deadline = T["lo"], T["hi"], dl
    cfg.pre_s = dev["sync_s"] + gnss
    cfg.gd = 0.0 if st.get("payload") == "transparent" else g["ground_delay_s"]
    cfg.L = L
    for l in range(L):
        lv = rach["ce"][l]
        cfg.reps[l], cfg.period[l], cfg.npre[l] = lv["reps"], lv["period_s"], lv["preambles"]
        cfg.ra_win[l], cfg.cr_timer[l], cfg.ctrl_s[l] = case.ra_win[l], case.cr_timer[l], case.ra_ctrl_s[l]
        tab = case.rar_tab[l]
        cfg.rar_nmax[l] = min(len(tab) - 1, NRAR - 1)
        for sz in range(1, cfg.rar_nmax[l] + 1):
            cfg.rar_sf[l * NRAR + sz], cfg.rar_req[l * NRAR + sz] = tab[sz]["sf"], tab[sz]["req"]
    cfg.preamble_s, cfg.backoff_s = rach["preamble_s"], rach["backoff_s"]
    cfg.rach_max, cfg.ce_attempts, cfg.harq_max = st["rach_max"], g["ce_attempts"], g["harq_max"]
    cfg.harq_proc, cfg.coh, cfg.avail, cfg.gap = g["harq_proc_s"], max(g["coh_s"], 1e-3), av, DL.CTRL_GAP_S
    cfg.ul_units = int(round(st["carriers_per_beam"] * c["carrier_ul_hz"] / unit))
    cfg.ul_dil = 1.0 / (1.0 - st["ctrl_overhead"])
    cfg.f_hz, cfg.resid_ppm, cfg.precomp_s, cfg.max_fo_frac = case.f, g["nbiot_residual_ppm"], g["precomp_update_s"], g["nbiot_max_fo_frac"]
    cfg.i_idle, cfg.i_rx, cfg.i_tx = dev["idle_ma"], dev["rx_ma"], i_tx
    cfg.q0 = dev["rx_ma"] * dev["sync_s"] + dev["gnss_ma"] * gnss
    cfg.setup_extra = dev["rx_ma"] * dev["setup_extra_rx_s"] + i_tx * dev["setup_extra_tx_s"]
    cfg.inact_s, cfg.rai, cfg.edt = dev["inactivity_s"], int(bool(st["rai"])), int(bool(st["edt"]))
    cfg.bar_mode = 1 if barring == "ac" else 0
    cfg.bar_step, cfg.bar_T, cfg.bar_hi, cfg.bar_lo = g.get("ac_step", 0.1), bar_T, bar_hi, bar_lo
    cfg.late_hi, cfg.ul_hi, cfg.bar_retry_s, cfg.bar_restrict = late_hi, ul_hi, bar_retry_s, int(bar_restrict)
    cfg.coll_hi, cfg.coll_lo = coll_hi, coll_lo
    if v22:                                              # v2.2 access timing (review of v19)
        for l in range(L):
            reps = rach["ce"][l]["reps"]
            if tech == "NBIOT":
                cfg.ra_off[l] = (0.041 if reps >= 64 else 0.004) if ra_offset else 0.0   # TS 36.321 5.1.4 (NB-IoT)
                cfg.pre_dur[l] = reps * rach["preamble_s"] + ((reps - 1) // 64) * 0.040   # TS 36.211 10.1.6.1 gap
                cfg.pd_T[l] = case.ra_rmax[l] * g["npdcch_g_ra"] * 1e-3 if align else 0.0   # NPDCCH search-space period
            else:
                cfg.ra_off[l] = 0.003                                        # BL/CE: 3 subframes
                cfg.pre_dur[l] = reps * rach["preamble_s"]
                cfg.pd_T[l] = 0.0
        cfg.msg3_k0 = 0.012 if tech == "NBIOT" else 0.006                   # k0 = 12 (IDelay 0); LTE n+6
        cfg.msg3_dmax = 0.052 if tech == "NBIOT" else 0.001                 # k0 up to 64 subframes; LTE-M UL delay bit
        if msg3_dmax is not None:
            cfg.msg3_dmax = msg3_dmax
        cfg.rar_defer = int(bool(rar_defer))
        cfg.cr_on_success, cfg.bi_rule = int(cr_on_success), int(bi_rule)
        cfg.bar_obs = int(bar_obs)
        if bar_obs:                                      # same offered load: share of responded preambles with >1 member
            cfg.coll_hi, cfg.coll_lo = obs_threshold(coll_hi), obs_threshold(coll_lo)
        if lvl_grant:
            cfg.lvl_grant = 1
            G_ = level_grants(case, recs)
            for l in range(L):
                cfg.g_n[l] = len(G_[l]["cands"])
                for i, cd in enumerate(G_[l]["cands"]):
                    cfg.g_ttb[l * NG + i], cfg.g_req[l * NG + i], cfg.g_units[l * NG + i] = cd["ttb"], cd["req"], cd["units"]
    else:
        for l in range(L):
            cfg.pre_dur[l] = rach["ce"][l]["reps"] * rach["preamble_s"]
    cfg.scale, cfg.seed, cfg.trace = scale, g["seed"], int(trace)
    if case.ant.kind != "multibeam":                    # broad footprint: background devices over the footprint
        cfg.fp, cfg.fp_cdf, cfg.probe_q, cfg.lam_probe = 1, K(footprint_cdf(case)), site_share(case, probe_q), K(T["lamp"])
    out = Out()
    tr = {}
    if trace:
        for nme in ("tr_arr", "tr_dl", "tr_late", "tr_ok", "tr_bar", "tr_w"):
            a = (ctypes.c_double * T["n"])(); tr[nme] = a; setattr(out, nme, ctypes.cast(a, DP))
    lh = (ctypes.c_double * LH_N)(); out.lat_hist = ctypes.cast(lh, DP)
    if ev_log:
        evb = (ctypes.c_double * (8 * ev_log))(); out.ev_log, out.ev_cap = ctypes.cast(evb, DP), float(ev_log)
    _lib().cellsim_run(ctypes.byref(cfg), ctypes.byref(out))
    W = out.W or 1.0
    f_ok = T["f_ok"]
    v = dev["v"] / 1000.0
    nd45 = case.devices_in_cell(45.0)[0] * scale
    area45 = case.cell_area(45.0)
    res = dict(stack=stack, scenario=scen, scale=scale, seed=g["seed"], barring=barring,
               devices_in_cell_at_45=nd45, cell_area_km2_at_45=area45, devices_per_km2=nd45 / area45,
               pdr_deadline=f_ok * out.W_ok / W, pdr=f_ok * out.W_del / W,
               pdr_deadline_confirmed=f_ok * out.W_conf / W,
               latency_mean_s=(out.W_lat / out.W_del) if out.W_del else None,
               energy_per_msg_j=f_ok * v * out.W_e / W,
               causes={k: f_ok * out.W_cause[i] / W + (T["f_exp"] if k == "expired" else T["f_lost"] if k == "no_coverage" else 0.0)
                        for i, k in enumerate(CAUSES)},
               by_level={str(l): dict(share=f_ok * out.W_lvl[l] / W, on_time=(out.W_lvl_ok[l] / out.W_lvl[l]) if out.W_lvl[l] else None,
                                      blocked=(out.W_lvl_blk[l] / out.W_lvl[l]) if out.W_lvl[l] else None) for l in range(L)},
               lost_frac=T["f_lost"], expired_frac=T["f_exp"],
               n_arrivals=out.n_arr, n_counted=out.n_counted, preambles=out.n_pre,
               msg3_collisions=out.n_coll, rar_pdus=out.n_pdu, rar_late=out.n_late,
               rar_late_frac=out.n_late / out.n_pdu if out.n_pdu else 0.0,
               barring_checks_barred=out.n_bar_ev, deferrals=out.n_defer,
               ac_bitmap_barred_mean=out.bar_mean[0], ab_per_nrsrp_thresh2_share=out.bar_mean[1],
               ab_per_nrsrp_thresh1_share=out.bar_mean[2],
               dl_busy_s=out.dl_busy, ul_busy_unit_s=out.ul_busy, max_dl_wait_s=out.max_dl_wait,
               dl_jobs=out.dl_jobs, fifo_inversions=out.inversions, grants=out.n_grant, grant_tx=out.n_grant_tx,
               final_tx=out.n_fin, unfinished=out.unfinished, fifo_violations=out.viol_fifo,
               window_violations=out.viol_win, preamble_collided_expected=out.coll_exp,
               preamble_collided_observed=out.coll_obs, sim_s=cfg.t1 - cfg.t0,
               cr_expiries=out.n_cr_exp, stale_finals=out.n_stale_fin, stale_grants=out.n_stale_grant,
               stale_contenders=out.n_stale_pre, duplicate_ul=out.n_dup_ul, untransmitted_grants=out.n_notx,
               cr_violations=out.viol_cr, window_open_violations=out.viol_open, msg3_not_granted=out.n_ul_full, responses_deferred=out.n_rar_defer, model_v22=bool(v22),
               lat_hist=[f_ok * x / W for x in lh])
    ls = lat_summary(list(lh), 1.0)
    res.update(latency_p50_s=ls["p50"], latency_p95_s=ls["p95"])
    if trace:
        res["trace"] = {k: list(a) for k, a in tr.items()}
    if ev_log:
        res["ev_log"] = [list(evb[8 * i:8 * i + 8]) for i in range(int(out.n_ev))]
        res["grant"] = level_grants(case, recs) if v22 and lvl_grant else None
    return res


EDT_TBS = [328, 408, 504, 584, 680, 808, 936, 1000]     # edt-TBS-r15 values of the maximum Msg3 TBS


def obs_threshold(c):
    """Share of responded preambles with more than one member at the Poisson offered load at which a share c of
    preamble transmissions collide (the information-rich controller's threshold)."""
    g = -math.log(1.0 - c)
    return (1.0 - math.exp(-g) - g * math.exp(-g)) / (1.0 - math.exp(-g))


def level_grants(case, recs, q=0.05):
    """v2.2: the Msg3 grant of each coverage level is fixed before the device is known (EDT). The message is padded
    to the smallest configured EDT TBS that carries it. The level's design point is the q-quantile long-term C/N0 of
    the devices whose initial level is l, less the link-adaptation margin. The candidates are, for every NB-IoT
    allocation (1 x 3.75 kHz, 1, 3, 6 and 12 x 15 kHz), the Rel-13 NPUSCH table entry with the shortest airtime that
    closes the design point; at response time the base station picks the candidate that ends first given the uplink
    pool (the subcarrier indication of the response grant). LTE-M: 1, 2, 3 and 6 resource blocks at the link-adapted
    rate of the design point, limited by the allocation."""
    g, tech = case.g, case.tech
    L = len(case.rach["ce"])
    tbs = next((t for t in EDT_TBS if t >= case.bits), None)
    if tbs is None:
        raise ValueError("message above the largest EDT TBS")
    out = []
    pool = sorted(r["cn0"] for r in recs if r["acq"] and r["ulok"])
    for l in range(L):
        c = sorted(r["cn0"] for r in recs if r["acq"] and r["ulok"] and r["l0"] == l) or pool
        cq = c[min(len(c) - 1, int(q * len(c)))]
        design = cq - g["la_margin_db"]
        cands = []
        if tech == "NBIOT":
            beta = NB.CALIBRATION[g["nbiot_calibration"]]
            for a in NB.ALLOC:
                best = None
                for itbs, row in enumerate(NB.TBS_REL13):
                    if a[4] and itbs > 10:
                        continue
                    for ni, t_ in enumerate(row):
                        if t_ is None or t_ < tbs:
                            continue
                        for nrep in NB.NREP:
                            cn0 = NB.required_snr_db(a, itbs, ni, nrep, t_, beta) + 10 * math.log10(a[1])
                            if cn0 > design:
                                continue
                            ttb = NB.NRU[ni] * a[2] * nrep
                            if best is None or ttb < best["ttb"] - 1e-12:
                                best = dict(alloc=a[0], itbs=itbs, nru=NB.NRU[ni], nrep=nrep, tbs_used=t_, ttb=ttb,
                                            req=cn0, units=max(1, int(round(a[1] / 3750.0))))
                            break                   # more repetitions only lengthen the airtime
                if best:
                    cands.append(best)
            if not cands:                           # the design point closes nothing: the most robust entry
                f0 = NB.frontier(tbs, calibration=g["nbiot_calibration"], objective="resource")[0]
                cands.append(dict(alloc=f0["alloc"], itbs=f0["itbs"], nru=f0["nru"], nrep=f0["nrep"], ttb=f0["tb_airtime_s"],
                                  req=f0["cn0_req_dbhz"], units=max(1, int(round(f0["b_hz"] / 3750.0)))))
        else:
            cp = P.CELLULAR[tech]
            r = P.cellular_rate_bps(tech, design) or cp["floor_bps"]
            for n in (1, 2, 3, 6):
                rn = min(r, n * 180000.0 * cp["eta_bps_hz"])
                cands.append(dict(prb=n, rate_bps=rn, ttb=tbs / rn, req=cp["ebn0_db"] + 10 * math.log10(rn), units=n))
        out.append(dict(tbs=tbs, cn0_q=cq, cands=cands))
    return out
