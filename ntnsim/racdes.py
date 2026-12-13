"""Discrete-event reference for contention-based random access with a
capacity-limited response downlink (v1.10, validation only).

The model follows every device, every preamble and every random-access
response explicitly, so it shares no formula with the stationary fixed
point of txn.solve_group. It is used in two steps:

1. LTE mode, checked against the 3GPP RAN overload study (TR 37.868
   V11.0.0, Tables 6.1.1, 6.2.2.1.1 and 6.4.1.1.1): 54 preambles, one random
   access opportunity every 5 ms, up to 10 preamble transmissions, preamble
   detection probability 1 - exp(-i) at the i-th transmission, a 5-subframe
   response window, 3 grants per response and one response per subframe,
   20 ms backoff, contention resolution timer 48 ms, Msg3/Msg4 HARQ failure
   10 % with 5 transmissions.
2. NB-IoT mode, with the coverage-level NPRACH configuration of ntnsim, the
   response PDU airtimes of downlink.rar_pdu_table and one NPDSCH server that
   carries responses first-come first-served; used to check the stationary
   fixed point and the downlink-limited access of the study.
"""
import math
import heapq
from .rng import Rng


def _beta34_inv_cdf(u):
    """Inverse CDF of Beta(3, 4) by bisection."""
    lo, hi = 0.0, 1.0
    for _ in range(50):
        x = 0.5 * (lo + hi)
        # regularized incomplete beta for a=3, b=4: sum_{j=3}^{6} C(6,j) x^j (1-x)^(6-j)
        c = sum(math.comb(6, j) * x ** j * (1 - x) ** (6 - j) for j in range(3, 7))
        if c < u:
            lo = x
        else:
            hi = x
    return 0.5 * (lo + hi)


def lte_tr37868(n_dev, model, seed=1, preambles=54, rao_ms=5, max_tx=10, rar_win=5, grants_per_rar=3,
                backoff_ms=20, cr_timer=48, harq_fail=0.1, harq_max=5, collided_rar=False):
    """Returns collision probability, access success probability, mean and 10/90 percentiles of preamble
    transmissions and access delay (ms), with the TR 37.868 definitions:
    collision probability = colliding preamble occasions / all preamble occasions in the distribution
    period; access success = devices completing access within max_tx preamble transmissions;
    access delay = first preamble transmission to completion of contention resolution (successful devices)."""
    rng = Rng(seed)
    T = 60000 if model == 1 else 10000
    arr = sorted((rng.random() * T if model == 1 else _beta34_inv_cdf(rng.random()) * T) for _ in range(n_dev))
    # ready[d] = earliest time (ms) the device may send its next preamble
    ready = [(a, d) for d, a in enumerate(arr)]
    heapq.heapify(ready)
    ntx = [0] * n_dev
    first = [None] * n_dev
    done_t = [None] * n_dev
    coll_occ = occ = 0

    def harq():
        for n in range(1, harq_max + 1):
            if rng.random() >= harq_fail:
                return n
        return None
    t = 1
    t_end = T + 2000
    while ready and t < t_end + 20000:
        cand = []
        while ready and ready[0][0] <= t:
            cand.append(heapq.heappop(ready)[1])
        if t <= T:
            occ += preambles
        if cand:
            by = {}
            for d in cand:
                ntx[d] += 1
                if first[d] is None:
                    first[d] = t
                by.setdefault(rng.randint(preambles), []).append(d)
            if t <= T:
                coll_occ += sum(1 for v in by.values() if len(v) > 1)
            detected = []
            for p, ds in by.items():
                det = [d for d in ds if rng.random() < 1 - math.exp(-ntx[d])]
                if det and (collided_rar or len(ds) == 1):
                    detected.append((p, ds, det))
            # responses: one per subframe of the window, grants_per_rar grants each
            order = list(range(len(detected)))
            for i in range(len(order) - 1, 0, -1):
                j = rng.randint(i + 1)
                order[i], order[j] = order[j], order[i]
            cap = rar_win * grants_per_rar
            granted = set(order[:cap])
            for k, (p, ds, det) in enumerate(detected):
                if k in granted:
                    sub = order.index(k) // grants_per_rar          # response subframe inside the window
                    t_rar = t + 3 + sub
                    if len(ds) == 1:
                        # Msg3 6 ms after the response, Msg4 5 ms after Msg3; each with non-adaptive HARQ (8 ms RTT)
                        n3, n4 = harq(), harq()
                        if n3 is not None and n4 is not None:
                            d = ds[0]
                            done_t[d] = t_rar + 6 + 8 * (n3 - 1) + 5 + 8 * (n4 - 1)
                            continue
                        retry_at = t_rar + 6 + cr_timer
                        fail = ds
                    else:
                        retry_at = t_rar + 6 + cr_timer                 # Msg3 collision: contention resolution fails
                        fail = ds
                    for d in fail:
                        if ntx[d] < max_tx:
                            heapq.heappush(ready, (retry_at + rng.random() * backoff_ms, d))
                    continue
                for d in ds:                                           # no response in the window
                    if ntx[d] < max_tx:
                        heapq.heappush(ready, (t + 3 + rar_win + rng.random() * backoff_ms, d))
            for p, ds in by.items():                                   # undetected preambles
                if not any(ds is x[1] for x in detected):
                    for d in ds:
                        if ntx[d] < max_tx:
                            heapq.heappush(ready, (t + 3 + rar_win + rng.random() * backoff_ms, d))
        t += rao_ms
    succ = [d for d in range(n_dev) if done_t[d] is not None]
    dly = sorted(done_t[d] - first[d] for d in succ)
    ntx_s = sorted(ntx[d] for d in succ)
    q = lambda a, p: a[min(len(a) - 1, int(p * len(a)))] if a else None
    return dict(n=n_dev, model=model, collision=coll_occ / max(occ, 1), success=len(succ) / n_dev,
                ntx_mean=sum(ntx_s) / len(ntx_s) if ntx_s else None, ntx_p10=q(ntx_s, 0.1), ntx_p90=q(ntx_s, 0.9),
                delay_mean=sum(dly) / len(dly) if dly else None, delay_p10=q(dly, 0.1), delay_p90=q(dly, 0.9))


TR37868 = {  # TR 37.868 V11.0.0 Table 6.4.1.1.1 (LTE FDD)
    (1, 5000): dict(collision=0.0001, success=1.0, ntx_mean=1.43, delay_mean=25.60),
    (1, 10000): dict(collision=0.0003, success=1.0, ntx_mean=1.45, delay_mean=26.05),
    (1, 30000): dict(collision=0.0022, success=1.0, ntx_mean=1.50, delay_mean=27.35),
    (2, 5000): dict(collision=0.0045, success=1.0, ntx_mean=1.56, delay_mean=29.06),
    (2, 10000): dict(collision=0.0198, success=1.0, ntx_mean=1.77, delay_mean=34.65),
    (2, 30000): dict(collision=0.4776, success=0.295, ntx_mean=3.49, delay_mean=76.81),
}


def nbiot_group_des(case, items, lam, sol, horizon_s=20000.0, warm_s=2000.0, seed=11):
    """Event-level replay of one ntnsim group (v1.11, chronological).

    Poisson message arrivals at rate lam drawn from the group's link records; explicit NPRACH occasions per
    coverage level; preamble choice and collisions; one response job per occasion, carrying the PDUs of all
    detected non-empty preambles, that ARRIVES at the satellite-gNB half a round trip after the preamble ends and
    joins one first-in first-out NPDSCH server shared with the final downlink messages; jobs are served strictly
    in arrival order. A response counts only if its control ends inside the response window, which opens one
    round trip after the preamble. A collided device that decodes its response sends Msg3 and waits for the
    contention-resolution timer. Access-class barring per level with the escalation restriction, backoff and
    level escalation follow the model. Barring fractions, response drop and data admission are taken from the
    fixed point; everything else is simulated."""
    from . import downlink as DL
    rng = Rng(seed)
    g, st, tech = case.g, case.st, case.tech
    rach = case.rach
    L = len(rach["ce"])
    M, n_lvl = st["rach_max"], g["ce_attempts"]
    av = DL.TECH[tech]["avail"]
    acq = [x for x in items if x.get("acq")]
    frac_acq = len(acq) / len(items)
    b = sol.get("b", [1.0 - x for x in sol["al"]])
    restrict = sol.get("restrict", False)
    pd, fdl = sol["pd"], sol["fdl"]
    win = case.ra_win
    crt = case.cr_timer
    ctrl_s = case.ra_ctrl_s
    T = horizon_s + warm_s
    rtt = case.rtt_s(45.0)
    t, arrivals = 0.0, []
    while True:
        t += -math.log(1 - rng.random()) / (lam * frac_acq)
        if t >= T:
            break
        arrivals.append((t, acq[rng.randint(len(acq))]))
    devs = []
    pending = [[] for _ in range(L)]
    st_ = dict(n=0, barred=0, ok=0, fail=0, att=0, coll_l=[0] * L, det_l=[0] * L, late_l=[0] * L, sent_l=[0] * L)
    for ta, x in arrivals:
        d = dict(x=x, l=x["l0"], a_l=0, n=0, t0=ta, measured=ta >= warm_s, ac=rng.random())
        barred = (d["ac"] < b[x["l0"]]) if restrict else (d["ac"] >= 1.0 - b[x["l0"]])
        if barred:
            if d["measured"]:
                st_["n"] += 1; st_["barred"] += 1
            continue
        devs.append(d)
        heapq.heappush(pending[x["l0"]], (ta, len(devs) - 1))

    def retry(i, t_next):
        d = devs[i]
        if d["n"] >= M:
            if d["measured"]:
                st_["n"] += 1; st_["fail"] += 1
            return
        if d["a_l"] >= n_lvl:
            if restrict:
                up = next((k for k in range(d["l"] + 1, L) if d["ac"] >= b[k]), None)
            else:
                up = d["l"] + 1 if d["l"] < L - 1 else None
            if up is not None:
                d["l"], d["a_l"] = up, 0
        heapq.heappush(pending[d["l"]], (t_next, i))

    ev, seq = [], 0                                   # (time, order, kind, payload)

    def push(tt, kind, payload):
        nonlocal seq
        heapq.heappush(ev, (tt, seq, kind, payload)); seq += 1
    for l in range(L):
        per = rach["ce"][l]["period_s"]
        k = 0
        while k * per < T + 60:
            push(k * per, "occ", l); k += 1
    srv_free, busy, waits, last_arr, inversions = 0.0, 0.0, [], -1.0, 0

    def busy_fix(s0, booked, used):
        """serve() booked the whole job; give back the airtime of responses that were dropped as late."""
        nonlocal busy
        lo, hi = max(s0 + used, warm_s), min(s0 + booked, T)
        if hi > lo:
            busy -= hi - lo

    def serve(t_arr, dur):
        nonlocal srv_free, busy, last_arr, inversions
        if t_arr < last_arr - 1e-12:
            inversions += 1
        last_arr = t_arr
        s0 = max(t_arr, srv_free)
        srv_free = s0 + dur
        lo, hi = max(s0, warm_s), min(srv_free, T)
        if hi > lo:
            busy += hi - lo
        return s0
    while ev:
        t_e, _, kind, pay = heapq.heappop(ev)
        if t_e > T + 60:
            break
        if kind == "data":
            serve(t_e, pay)
            continue
        if kind == "rar":
            l, t_end, plan = pay
            tot = sum(p_[2] for p_ in plan)
            s0 = serve(t_e, tot)
            if t_e >= warm_s:
                waits.append(s0 - t_e)
            w_end = t_end + rtt + win[l]                     # window closes (UE time)
            t_pdu = s0
            used = 0.0
            for sz, sent, dur, req, members in plan:
                late = t_pdu + rtt / 2 + ctrl_s[l] > w_end      # a response that cannot meet the window is not sent
                for (ids, det_ids) in members:
                    for i in ids:
                        d = devs[i]; x = d["x"]
                        if d["measured"] and sent:
                            st_["sent_l"][l] += 1
                            st_["late_l"][l] += 1 if late else 0
                        ok = sent and not late and i in det_ids and x["snr_dl"] + x["fz"][rng.randint(len(x["fz"]))] >= req
                        t_rx = t_pdu + rtt / 2 + dur
                        if ok and len(det_ids) == 1:
                            if d["measured"]:
                                st_["n"] += 1; st_["ok"] += 1
                            if x["ul_ok"] and rng.random() < fdl and x.get("_t1", 0.0) > 0:
                                push(t_rx + 0.5, "data", x["_t1"])
                            continue
                        if ok:                                 # decoded, collided: Msg3 and contention resolution
                            m3 = x["t_tb"] if x["ul_ok"] else 0.0
                            retry(i, t_rx + m3 + crt[l] + rng.random() * rach["backoff_s"])
                        else:
                            retry(i, w_end + rng.random() * rach["backoff_s"])
                if sent and not late:
                    t_pdu += dur
                    used += dur
            srv_free = s0 + used                             # only responses sent in time occupy the NPDSCH
            busy_fix(s0, tot, used)
            continue
        l = pay                                              # NPRACH occasion
        lv = rach["ce"][l]
        cand = []
        while pending[l] and pending[l][0][0] <= t_e:
            cand.append(heapq.heappop(pending[l])[1])
        if not cand:
            continue
        t_end = t_e + lv["reps"] * rach["preamble_s"]
        by = {}
        for i in cand:
            d = devs[i]
            d["n"] += 1; d["a_l"] += 1
            if d["measured"]:
                st_["att"] += 1
            by.setdefault(rng.randint(lv["preambles"]), []).append(i)
        det_pre = []
        for p_, ids in by.items():
            det_ids = [i for i in ids if devs[i]["x"]["det"][l]]
            for i in det_ids:
                if devs[i]["measured"]:
                    st_["det_l"][l] += 1
                    if len(det_ids) > 1:
                        st_["coll_l"][l] += 1
            if det_ids:
                det_pre.append((ids, det_ids))
            else:
                for i in ids:
                    retry(i, t_end + rtt + win[l] + rng.random() * rach["backoff_s"])
        if not det_pre:
            continue
        for i in range(len(det_pre) - 1, 0, -1):
            j = rng.randint(i + 1); det_pre[i], det_pre[j] = det_pre[j], det_pre[i]
        tab = case.rar_tab[l]
        sizes = DL.rar_batch_pdus(tech, len(det_pre), len(tab) - 1)
        plan, pos = [], 0
        for sz in sizes:
            sent = rng.random() >= pd
            dur = tab[sz]["sf"] * 1e-3 / av if sent else 0.0
            plan.append((sz, sent, dur, tab[sz]["req"], det_pre[pos:pos + sz])); pos += sz
        push(t_end + rtt / 2, "rar", (l, t_end, plan))
    H = T - warm_s
    n_acc = st_["n"] - st_["barred"]
    return dict(access_success=st_["ok"] / n_acc if n_acc else None, barred=st_["barred"] / max(st_["n"], 1),
                pc=[st_["coll_l"][l] / st_["det_l"][l] if st_["det_l"][l] else None for l in range(L)],
                late=[st_["late_l"][l] / st_["sent_l"][l] if st_["sent_l"][l] else None for l in range(L)],
                rho_dl=busy / H, w_dl=sum(waits) / len(waits) if waits else 0.0,
                att_per_msg=st_["att"] / max(n_acc, 1), n_msgs=st_["n"], inversions=inversions)
