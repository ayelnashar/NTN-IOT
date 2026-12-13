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
     by fixed-point iteration with event-keyed common random numbers: fifteen
     damped steps (1/2), then averaging steps 1/(i-13), at most 30 in all. The
     standard deviation of confirmed delivery over the last ten iterates is
     reported as the fixed point's own Monte Carlo jitter. Because F is a Monte
     Carlo estimate, the residual |F(m)-m| at the returned state is reported in
     absolute terms and in units of its counting error; an evaluation is
     flagged converged when the transmission-weighted standardized residual is
     below 2 (v1.11).
R06  The network server acknowledges every received copy of a confirmed frame,
     including repeats of a frame it already delivered (deduplicated for the
     application, acknowledged on the air).
R07  The first transmission of every message uses the same channel model as
     the unconfirmed pass; blind copies (copies > 1) are not combined with
     retransmissions (every IoT-only and control stack of the study uses one
     copy).
"""
import math
import statistics

from . import access as A
from . import channel as CH
from . import downlink as DL
from . import energy as E
from . import geometry as G
from . import phy as P
from .rng import Rng

ACK_TIMEOUT_S = (1.0, 3.0)
N_DAMP = 15                                   # damped steps before the averaging steps


def _gkey(el, lam):
    return (int(el // 5) * 5, round(math.log10(max(lam, 1e-9)) * 10))


def run_lora_confirmed_retx(case, samples, nbtrans, iters=30, z_accept=2.0):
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
    m, a, base = {}, {}, {}

    def geo(s, t):
        """Timeline index, elevation, received power and Doppler at time t after the first transmission start."""
        j = min(s["j"] + int(t // dt), len(tl["el"]) - 1)
        if j != s["j"] and (not tl["vis"][j] or tl["sid"][j] != tl["sid"][s["j"]]):
            return None
        el = tl["el"][j]
        if j == s["j"]:
            return j, el, s["p"], s["fd"], s["fdr"]
        d_0, d_1 = G.slant_range_km(case.h, s["el"]), G.slant_range_km(case.h, el)
        g0 = case.ant.gain_toward(G.off_nadir_deg(case.h, s["el"]), s["off"])
        g1 = case.ant.gain_toward(G.off_nadir_deg(case.h, el), s["off"])
        p = s["p"] + CH.fspl_db(d_0, case.f) - CH.fspl_db(d_1, case.f) + g1 - g0
        return j, el, p, -case.f * tl["rr_kms"][j] / G.C_KMS, -case.f * tl["rra"][j] / G.C_KMS

    def simulate():
        """One pass with the current load multipliers. Every transmission is binned in the load group of the time
        it is sent (v1.11, R05): group g is offered lambda_g * m_g uplinks and lambda_g * own * a_g
        acknowledgments, where lambda_g is the first-transmission rate of that elevation and time."""
        cals = {}

        def cal_of(k):
            if k not in cals:
                cals[k] = DL.ack_calendar_params(base.get(k, 0.0) * own * a.get(k, 1.0), wins)
            return cals[k]
        out, cnt = [], {}
        for it in items:
            if it is None:
                out.append(None)
                continue
            s = it["s"]
            r_dl0 = Rng(it["sd"] ^ 0x5A5A5A5)
            k_f = g["fade_k_los_db"] if s["los"] else g["fade_k_nlos_db"]
            fades, fades_dl = {}, {}
            ph0 = Rng(it["sd"]).random() * coh
            phi = r_dl0.random() * 2 * math.pi                # one beam azimuth for the message's acknowledgments
            ph_dl = r_dl0.random() * coh                      # one downlink fading clock
            t, n_tx, n_rx, energy = 0.0, 0, 0, e_fix
            lat_ul = lat_c = None
            t_start = t_end = 0.0
            for n in range(nbtrans):
                r_ul = Rng((it["sd"] + 7919 * (n + 1)) & 0x7FFFFFFF)          # event-keyed streams
                r_dl = Rng(((it["sd"] ^ 0x5A5A5A5) + 7919 * (n + 1)) & 0x7FFFFFFF)
                if n > 0:
                    t_next = t_end + DL.RX2_DELAY_S + w_det[1] + r_ul.uniform(*ACK_TIMEOUT_S)
                    t = max(t_next, t_start + off_t)
                if t + toa > s["left"] or (discard and s["wait"] + t + toa > dl):
                    break
                gm = geo(s, t)
                if gm is None:
                    break
                j, el, p, fd, fdr = gm
                lam_b = it["lam0"] if n == 0 else case.msg_rate(el, j)
                k = _gkey(el, lam_b)
                c_ = cnt.setdefault(k, [0, 0, 0, 0.0])          # first tx, all tx, received copies, sum base rate
                c_[0] += 1 if n == 0 else 0
                c_[1] += 1
                if n == 0:
                    c_[3] += lam_b
                lam = lam_b * m.get(k, 1.0)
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
                cal = cal_of(k)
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
                c_[2] += 1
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
                t_a0 = t_end + win["delay"]
                # an acknowledgment was sent: the device receives the whole frame whether or not it decodes it
                energy += v * dev["rx_ma"] * (win["t"] - w_det[chosen] - (w_det[1] if chosen == 0 else 0.0))
                s_now = dict(s, el=el, p=p)
                snr_w = case.dl_snr_lt(s_now, phi, win["eirp"], win["f"])
                fad = A.faded_gain(r_dl0, fades_dl, ph_dl + t_a0, ph_dl + t_a0 + win["t"], coh, k_f)
                t_ack_end = t_a0 + win["t"]
                if snr_w + 10 * math.log10(max(fad, 1e-12)) >= P.LORA_SNR_DB[win["sf"]] and t_ack_end <= s["left"]:
                    lat_c = s["wait"] + t_ack_end
                    break
            out.append(dict(n_tx=n_tx, n_rx=n_rx, lat_ul=lat_ul, lat_c=lat_c, e=energy))
        return out, cals, cnt

    def residual(cnt, update, step):
        """Transmission-weighted residual of the map F(m) - m over groups, in absolute terms and in units of its
        own sampling error (counting noise sqrt(n)/n0); optionally applies the update."""
        num = numz = den = 0.0
        for k, (f0, f1, f2, lsum) in cnt.items():
            if f0 > 0:
                base[k] = lsum / f0
            elif k not in base:
                base[k] = 0.0
            denom = max(f0, 1)
            m_new, a_new = max(1.0, f1 / denom), f2 / denom
            m0, a0 = m.get(k, 1.0), a.get(k, 1.0)
            se_m, se_a = math.sqrt(max(f1, 1)) / denom, math.sqrt(max(f2, 1)) / denom
            num += f1 * max(abs(m_new - m0), abs(a_new - a0))
            numz += f1 * max(abs(m_new - m0) / se_m, abs(a_new - a0) / se_a)
            den += f1
            if update:
                m[k] = (1 - step) * m0 + step * m_new
                a[k] = (1 - step) * a0 + step * a_new
        return num / max(den, 1.0), numz / max(den, 1.0)
    hist, trace = [], []
    n_all = len(items)
    for it_ in range(iters):
        res, _, cnt = simulate()
        trace.append(sum(1 for r in res if r is not None and r["lat_c"] is not None and r["lat_c"] <= dl) / n_all)
        w_ = 0.5 if it_ < N_DAMP else 1.0 / (it_ - N_DAMP + 2)
        hist.append(residual(cnt, True, w_))
        if it_ >= N_DAMP + 5 and hist[-1][1] < 1.0:          # within one sampling error on average
            break
    res, cals, cnt = simulate()
    final_res, final_z = residual(cnt, False, 0.0)           # discrepancy at the returned state
    lat_conf = [None if r is None else r["lat_c"] for r in res]
    lat_cmode = [None if r is None else r["lat_ul"] for r in res]
    e_conf = [0.0 if r is None else r["e"] for r in res]
    tx = [r["n_tx"] for r in res if r is not None]
    extra = dict(nbtrans=nbtrans, mean_tx_per_msg=sum(tx) / len(tx) if tx else None,
                 load_multiplier_max=max(m.values(), default=1.0), ack_demand_per_msg_max=max(a.values(), default=0.0),
                 retx_fixed_point_iters=len(hist), retx_fixed_point_residual=final_res,
                 retx_fixed_point_residual_z=final_z, retx_converged=bool(final_z < z_accept),
                 retx_conf_jitter=(statistics.pstdev(trace[-10:]) if len(trace) >= 10 else None),
                 ack_service_min=min((c_["served"] for c_ in cals.values()), default=1.0),
                 dl_tx_occupancy_max=max((c_["occ"] for c_ in cals.values()), default=0.0))
    return dict(lat_conf=lat_conf, lat_cmode=lat_cmode, e_conf=e_conf, extra=extra)
