"""LoRaWAN confirmed uplinks with retransmission (v1.10).

R01  A confirmed uplink is sent up to NbTrans times. The device stops as soon
     as it receives the acknowledgement in RX1 or RX2 (LoRaWAN TS001-1.0.4,
     4.3.1.1 and 18.1; earlier versions resend after ACK_TIMEOUT).
R02  A retransmission starts ACK_TIMEOUT = U(1, 3) s after the end of the
     empty RX2 window (TS001-1.0.2, ACK_TIMEOUT 2 +/- 1 s) and not before the
     device's duty-cycle off-time after the previous transmission has passed.
R03  A retransmission is sent only if it ends inside the contact with the
     serving satellite and, with discard_expired, before the deadline.
R04  Geometry is re-read at each transmission start from the timeline (same
     pass): free-space loss, satellite gain and Doppler change; the
     large-scale shadowing draw and the beam offset of the message are kept.
     Small-scale fading continues on the message's own coherence-block clock.
R05  Load feedback: every transmission, first or repeated, is offered load.
     The uplink rate of each group is lambda * m_g, with m_g the mean number of
     transmissions per message in the group, and the acknowledgement demand is
     lambda * own * a_g, with a_g the mean number of uplinks per message that
     reach the gateway (each one is acknowledged, R06). m_g and a_g are solved
     by fixed-point iteration with common random numbers: four damped steps
     (1/2), then diminishing steps 1/(i-1) that average out the Monte Carlo
     jitter of small groups. The sample-weighted residual |F(m)-m| of the last step is reported.
R06  The network server acknowledges every received copy of a confirmed frame,
     including repeats of a frame it already delivered (deduplicated for the
     application, acknowledged on the air).
R07  The first transmission of every message uses the same channel model as
     the unconfirmed pass; blind copies (copies > 1) are not combined with
     retransmissions (every IoT-only and control stack of the study uses one
     copy).
"""
import math

from . import access as A
from . import channel as CH
from . import downlink as DL
from . import energy as E
from . import geometry as G
from . import phy as P
from .rng import Rng

ACK_TIMEOUT_S = (1.0, 3.0)


def _gkey(el, lam):
    return (int(el // 5) * 5, round(math.log10(max(lam, 1e-9)) * 10))


def run_lora_confirmed_retx(case, samples, nbtrans, iters=14, tol=5e-3):
    st, g, sc, tech = case.st, case.g, case.sc, case.tech
    tl, dt = case.tl, case.tl["dt"]
    wins = case.ack_win
    toa = case.toa
    dcl = st.get("duty_cycle_limit")
    off_t = toa / dcl if dcl else 0.0                  # start-to-start spacing allowed by the duty cycle
    dl, discard = sc["deadline_s"], g["discard_expired"]
    copies = st.get("copies", 1)
    own = 1.0 / (copies * (1.0 + st.get("other_networks_load", 0.0)))
    dev = E.DEVICES[st["device"]]
    v = dev["v"] / 1000.0
    i_tx = E.tx_ma(dev, st["ptx_dbm"])
    w_det = [g["rx_window_symbols"] * P.lora_symbol_s(w["sf"]) for w in wins]
    e_tx = v * (i_tx * toa + dev["rx_ma"] * sum(w_det))       # one transmission and its two empty windows
    e_fix = v * (dev["mcu_ma"] * dev["mcu_s"] + (dev["gnss_ma"] * dev["gnss_hot_s"] if sc["gnss_per_msg"] else 0.0))
    span_lo = -max(w["t"] for w in wins)
    coh = max(g["coh_s"], 1e-3)
    cap = g["capture_db"]
    seed = g["seed"]
    srng = Rng(seed + 505)
    items = []
    for s in samples:
        if s is None or s["expired"] or (discard and s["wait"] > dl):
            items.append(None)
            continue
        lam0 = case.msg_rate(s["el"], s["j"])
        items.append(dict(s=s, lam0=lam0, gkey=_gkey(s["el"], lam0), sd=srng.randint(2 ** 31 - 1)))
    keys = sorted({it["gkey"] for it in items if it is not None})
    m = {k: 1.0 for k in keys}
    a = {k: 1.0 for k in keys}

    def geo(s, t):
        """Elevation, received power and Doppler at time t after the message's first transmission start."""
        j = min(s["j"] + int(t // dt), len(tl["el"]) - 1)
        if j != s["j"] and (not tl["vis"][j] or tl["sid"][j] != tl["sid"][s["j"]]):
            return None
        el = tl["el"][j]
        if j == s["j"]:
            return el, s["p"], s["fd"], s["fdr"]
        d_0, d_1 = G.slant_range_km(case.h, s["el"]), G.slant_range_km(case.h, el)
        g0 = case.ant.gain_toward(G.off_nadir_deg(case.h, s["el"]), s["off"])
        g1 = case.ant.gain_toward(G.off_nadir_deg(case.h, el), s["off"])
        p = s["p"] + CH.fspl_db(d_0, case.f) - CH.fspl_db(d_1, case.f) + g1 - g0
        return el, p, -case.f * tl["rr_kms"][j] / G.C_KMS, -case.f * tl["rra"][j] / G.C_KMS

    def simulate(final):
        cals = {k: DL.ack_calendar_params(it_lam[k] * own * a[k], wins) for k in keys}
        out = []
        for it in items:
            if it is None:
                out.append(None)
                continue
            s = it["s"]
            r_ul, r_dl = Rng(it["sd"]), Rng(it["sd"] ^ 0x5A5A5A5)
            lam = it["lam0"] * m[it["gkey"]]
            k_f = g["fade_k_los_db"] if s["los"] else g["fade_k_nlos_db"]
            fades = {}
            ph0 = r_ul.random() * coh
            t, n_tx, n_rx, energy = 0.0, 0, 0, e_fix
            lat_ul = lat_c = None
            for n in range(nbtrans):
                if n > 0:
                    t_next = t_end + DL.RX2_DELAY_S + w_det[1] + r_ul.uniform(*ACK_TIMEOUT_S)
                    t = max(t_next, t_start + off_t)
                if t + toa > s["left"] or (discard and s["wait"] + t + toa > dl):
                    break
                gm = geo(s, t)
                if gm is None:
                    break
                el, p, fd, fdr = gm
                t_start, t_end = t, t + toa
                n_tx += 1
                energy += e_tx
                offset = abs(fd) + g["osc_ppm"] * 1e-6 * case.f
                if tech == "LORA":
                    dop = P.lora_doppler_ok(st["sf"], 125e3, offset, fdr)
                else:
                    dop = P.lrfhss_doppler_ok(fdr) and (g["lrfhss_acq_hz"] is None or offset <= g["lrfhss_acq_hz"])
                if not dop:
                    continue
                n0e = case.n0_eff(el)
                pool = case.pool(el)
                p_mw = 10 ** (p / 10)
                flags = None
                if tech == "LORA":
                    fad = 10 * math.log10(max(A.faded_gain(r_ul, fades, ph0 + t, ph0 + t + toa, coh, k_f), 1e-12))
                    snr = p + fad - n0e - 10 * math.log10(125e3)
                    ok, _ = A.lora_attempt(r_ul, snr, case.snr_req, p_mw * 10 ** (fad / 10),
                                           lam / st["channels"] * 2 * toa, pool, cap)
                else:
                    snr = p - n0e - 10 * math.log10(P.LRFHSS_OBW_HZ)
                    if g["lrfhss_model"] == "packet":
                        res_ = A.lrfhss_attempt_packet(r_ul, snr, case.frame, p_mw, lam, pool, cap, k_f,
                                                       n_grids=case.frame["C"] // case.frame["grid"],
                                                       coh_s=g["coh_s"], fades=fades, t_start=ph0 + t,
                                                       return_flags=True)
                        ok, flags = res_[0], res_[3]
                    else:
                        a_h, a_f = A.lrfhss_overlap_means(lam, case.frame)
                        ok, _ = A.lrfhss_attempt(r_ul, snr, case.frame, p_mw, a_h, a_f, pool, cap, k_f)
                if not ok:
                    continue
                cal = cals[it["gkey"]]
                iv = DL.sample_calendar(r_dl, cal, t + span_lo, t_end + DL.RX2_DELAY_S + 1e-6, wins)
                if case.half_duplex and iv:
                    if tech == "LRFHSS":
                        fl = flags or [True] * (case.frame["nh"] + case.frame["nf"])
                        ok = DL.joint_lrfhss_ok(fl, case.frame, t, iv, P.LRFHSS_TH_S, P.LRFHSS_TF_S)
                    else:
                        ok = not DL.overlaps(iv, t, t_end)
                if not ok:
                    continue                                   # blanked: the gateway was transmitting
                n_rx += 1
                if lat_ul is None:
                    lat_ul = s["wait"] + t_end + (g["ground_delay_s"] if st.get("payload") == "regenerative"
                                                  else case.rtt_s(el) / 2)
                chosen = None
                for w in (0, 1):
                    if not wins[w]["used"] or DL.busy_at(iv, t_end + wins[w]["delay"]):
                        continue
                    if r_dl.random() >= cal["a"][w]:
                        continue
                    chosen = w
                    break
                if chosen is None:
                    continue
                win = wins[chosen]
                s_now = dict(s, el=el, p=p)
                snr_w = case.dl_snr_lt(s_now, r_dl.random() * 2 * math.pi, win["eirp"], win["f"])
                ph = r_dl.random() * coh
                fad = A.faded_gain(r_dl, {}, ph, ph + win["t"], coh, k_f)
                t_ack_end = t_end + win["delay"] + win["t"]
                if snr_w + 10 * math.log10(max(fad, 1e-12)) >= P.LORA_SNR_DB[win["sf"]] and t_ack_end <= s["left"]:
                    energy += v * dev["rx_ma"] * (win["t"] - w_det[chosen] - (w_det[1] if chosen == 0 else 0.0))
                    lat_c = s["wait"] + t_ack_end
                    break
            out.append(dict(gkey=it["gkey"], n_tx=n_tx, n_rx=n_rx, lat_ul=lat_ul, lat_c=lat_c, e=energy))
        return out, cals

    it_lam = {}
    for k in keys:
        ls = [it["lam0"] for it in items if it is not None and it["gkey"] == k]
        it_lam[k] = sum(ls) / len(ls)
    hist, traj = [], []
    for it_ in range(iters):
        res, _ = simulate(False)
        dm, n_all = 0.0, 0
        for k in keys:
            rs = [r for r in res if r is not None and r["gkey"] == k]
            m_new = max(1.0, sum(r["n_tx"] for r in rs) / len(rs))
            a_new = sum(r["n_rx"] for r in rs) / len(rs)
            dm += len(rs) * max(abs(m_new - m[k]), abs(a_new - a[k]))    # sample-weighted residual
            n_all += len(rs)
            w_ = 0.5 if it_ < 4 else 1.0 / (it_ - 1)       # damped, then diminishing (Robbins-Monro) steps
            m[k] = (1 - w_) * m[k] + w_ * m_new
            a[k] = (1 - w_) * a[k] + w_ * a_new
        dm /= max(n_all, 1)
        hist.append(dm)
        traj.append(dict(m))
        if dm < tol:
            break
    res, cals = simulate(True)
    lat_conf = [None if r is None else r["lat_c"] for r in res]
    lat_cmode = [None if r is None else r["lat_ul"] for r in res]
    e_conf = [0.0 if r is None else r["e"] for r in res]
    tx = [r["n_tx"] for r in res if r is not None]
    extra = dict(nbtrans=nbtrans, mean_tx_per_msg=sum(tx) / len(tx) if tx else None,
                 load_multiplier_max=max(m.values(), default=1.0), ack_demand_per_msg_max=max(a.values(), default=0.0),
                 retx_fixed_point_iters=len(hist), retx_fixed_point_residual=hist[-1] if hist else None, retx_traj=traj,
                 ack_service_min=min((c_["served"] for c_ in cals.values()), default=1.0),
                 dl_tx_occupancy_max=max((c_["occ"] for c_ in cals.values()), default=0.0))
    return dict(lat_conf=lat_conf, lat_cmode=lat_cmode, e_conf=e_conf, extra=extra)
