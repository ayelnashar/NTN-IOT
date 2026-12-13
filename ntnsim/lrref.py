"""Independent brute-force reference for the LR-FHSS receiver rule (v2.1 validation).

A Poisson stream of packets at a constant rate; each packet picks one of the C/grid grids and, for every header
replica and fragment, a channel of its grid different from the previous element's. With equal powers and no
capture, an element is lost when any element of another packet overlaps it on the same channel; a packet
succeeds with at least one header and `need` fragments. The code shares nothing with csrc/lorasim.c."""
import numpy as np

TH, TF = 0.233472, 0.1024


def success(lam, frame, horizon_s=3000.0, seed=1, guard_s=20.0):
    rng = np.random.default_rng(seed)
    n = rng.poisson(lam * (horizon_s + 2 * guard_s))
    t0 = np.sort(rng.uniform(-guard_s, horizon_s + guard_s, n))
    nh, nf, need = frame["nh"], frame["nf"], frame["need"]
    grid, ng = frame["grid"], frame["C"] // frame["grid"]
    dur = np.array([TH] * nh + [TF] * (nf - 1) + [frame["t_last_s"]])
    off = np.concatenate([[0.0], np.cumsum(dur)[:-1]])
    ne = nh + nf
    g = rng.integers(0, ng, n)
    ch = np.empty((n, ne), dtype=np.int64)
    ch[:, 0] = rng.integers(0, grid, n)
    for k in range(1, ne):                       # uniform over the grid's other channels
        c = rng.integers(0, grid - 1, n)
        ch[:, k] = np.where(c >= ch[:, k - 1], c + 1, c)
    s = (t0[:, None] + off[None, :]).ravel()
    e = s + np.tile(dur, n)
    cid = (g[:, None] * grid + ch).ravel()
    pkt = np.repeat(np.arange(n), ne)
    lost = np.zeros(n * ne, dtype=bool)
    order = np.lexsort((s, cid))
    cs, ss, es, ps = cid[order], s[order], e[order], pkt[order]
    # an element collides if the previous element on its channel ends after it starts (running maximum of ends)
    # or the next one starts before it ends; elements of the same packet never share a channel consecutively
    newc = np.r_[True, cs[1:] != cs[:-1]]
    prev_max = np.empty_like(es)
    m = -np.inf
    for i in range(len(es)):                     # running max of ends within each channel
        if newc[i]:
            m = -np.inf
        prev_max[i] = m
        if es[i] > m:
            m = es[i]
    hit = prev_max > ss
    nxt = np.r_[ss[1:], np.inf]
    same_next = np.r_[cs[1:] == cs[:-1], False]
    hit |= same_next & (nxt < es)
    lost[order] = hit
    lost = lost.reshape(n, ne)
    ok = ((~lost[:, :nh]).sum(1) >= 1) & ((~lost[:, nh:]).sum(1) >= need)
    sel = (t0 >= 0) & (t0 < horizon_s)
    return float(ok[sel].mean()), int(sel.sum())
