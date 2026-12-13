"""Per-step traces of one day of CTRL-NBIOT at a given density, with and without barring; picks the contact with
the most message starts in the arrival window. Usage: PYTHONPATH=. python3 scripts/chrono_trace.py KM2 OUTDIR"""
import json, sys
from ntnsim import cellsim as CS
from ntnsim.engine import Case
km2, out = float(sys.argv[1]), sys.argv[2]
c = Case("CTRL-NBIOT", "utility_wells", cache_dir="/tmp/tlcache")
tl = c.tl
res = {}
for pol in ("ac", "none"):
    res[pol] = CS.run("CTRL-NBIOT", "utility_wells", km2 / 0.05, seed=20261122, barring=pol, trace=True,
                      cache_dir="/tmp/tlcache")
arr = res["ac"]["trace"]["tr_arr"]
best, bj = -1, None
j = c.a0
while j < c.a0 + c.n_arr:
    if tl["vis"][j] and (j == 0 or not tl["vis"][j - 1]):
        e = tl["pass_end"][j]
        tot = sum(arr[j:e + 1])
        if tot > best:
            best, bj = tot, (j, e)
        j = e + 1
    else:
        j += 1
for pol in ("ac", "none"):
    r = res[pol]
    r["pass"] = bj
    r["el"] = tl["el"][bj[0]:bj[1] + 1]
    json.dump(r, open("%s/trace_%s.json" % (out, pol), "w"))
print("pass", bj, "starts", best, "el range", min(tl["el"][bj[0]:bj[1] + 1]), max(tl["el"][bj[0]:bj[1] + 1]))
