"""Capacity from delivery-versus-load curves of the chronological simulators.

Per replication (seed) the capacity is the load at which the curve first crosses the target, by linear
interpolation between the two grid loads around the crossing (the curves are evaluated on the same grid for every
seed). The point estimate is the mean over replications with a Student-t 95 % interval; paired ratios use the
seed-paired log ratio. Usage:
  python3 scripts/chrono_capacity.py FILE[,FILE...] [key=pdr_deadline] [target=0.9] [filter json]"""
import json, math, sys
from collections import defaultdict

T975 = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571, 7: 2.447, 8: 2.365, 9: 2.306, 10: 2.262, 11: 2.228,
        12: 2.201, 13: 2.179, 14: 2.160, 15: 2.145, 16: 2.131, 20: 2.093, 30: 2.045}


def tint(v):
    n = len(v); m = sum(v) / n
    if n < 2:
        return m, None, None
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1)); t = T975.get(n, 2.0)
    return m, m - t * sd / math.sqrt(n), m + t * sd / math.sqrt(n)


def load(files, flt=None):
    rows = []
    for f in files:
        for l in open(f):
            r = json.loads(l)
            if flt and any(r.get(k) != v for k, v in flt.items()):
                continue
            rows.append(r)
    return rows


def crossings(rows, key="pdr_deadline", target=0.9):
    """{seed: (capacity km^-2 at 45 deg, monotone flag, n points)}; capacity uses the cell-area density reported
    by the run (devices_per_km2)."""
    by = defaultdict(dict)
    for r in rows:
        v = key(r) if callable(key) else r[key]
        if v is not None:
            by[r["seed"]][r["devices_per_km2"]] = v
    out = {}
    for sd, cur in by.items():
        xs = sorted(cur)
        ys = [cur[x] for x in xs]
        mono = all(ys[i + 1] <= ys[i] + 0.005 for i in range(len(ys) - 1))
        cap = None
        if ys and ys[0] < target:
            cap = ("below", xs[0])
        else:
            for i in range(len(xs) - 1):
                if ys[i] >= target > ys[i + 1]:
                    cap = xs[i] + (ys[i] - target) / (ys[i] - ys[i + 1]) * (xs[i + 1] - xs[i]); break
            if cap is None:
                cap = ("above", xs[-1])
        out[sd] = (cap, mono, len(xs))
    return out


def contention_ok(r):
    """1 - (collision + blocking) / (delivered + collision + blocking): the contention metric of the stationary
    study (capacity where collision and blocking reach 10 % of the link-feasible messages)."""
    c = r["causes"]
    den = r["pdr"] + c["collision"] + c["blocked"]
    return 1.0 - (c["collision"] + c["blocked"]) / den if den > 0 else None   # v2.2: undefined without exposure


def summary(cr):
    v = [c for c, _, _ in cr.values() if isinstance(c, float)]
    m, lo, hi = tint(v) if v else (None, None, None)
    bd = [c for c, _, _ in cr.values() if not isinstance(c, float)]
    # v2.2: censored replications are reported, not averaged; with any censoring the estimate is a bound
    return dict(mean=m, ci95=(lo, hi), n=len(v), per_seed=v, monotone=all(x[1] for x in cr.values()),
                boundary=bd, n_censored=len(bd), n_seeds=len(cr),
                below=max((b[1] for b in bd if b[0] == "below"), default=None),
                above=min((b[1] for b in bd if b[0] == "above"), default=None))


def paired_ratio(ca, cb):
    seeds = sorted(set(ca) & set(cb))
    lr = [math.log(ca[s][0] / cb[s][0]) for s in seeds if isinstance(ca[s][0], float) and isinstance(cb[s][0], float)]
    if len(lr) < 2:
        return dict(ratio=math.exp(lr[0]) if lr else None, ci95=None, n=len(lr))
    m, lo, hi = tint(lr)
    return dict(ratio=math.exp(m), ci95=(math.exp(lo), math.exp(hi)) if lo is not None else None, n=len(lr))


if __name__ == "__main__":
    files = sys.argv[1].split(",")
    key = sys.argv[2] if len(sys.argv) > 2 else "pdr_deadline"
    target = float(sys.argv[3]) if len(sys.argv) > 3 else 0.9
    flt = json.loads(sys.argv[4]) if len(sys.argv) > 4 else None
    print(json.dumps(summary(crossings(load(files, flt), key, target)), indent=1))
