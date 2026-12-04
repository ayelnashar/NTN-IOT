"""Usage: PYTHONPATH=. python3 scripts/extval_rach_replay.py <ce_barring|uniform|rar_priority> <load_scale> <horizon_s>
(load_scale 382 is the CTRL-NBIOT capacity, 19.45 devices/km^2; 203 the no-barring capacity)."""
import sys, json, math
import ntnsim.txn as TX
from ntnsim.engine import run_case
from ntnsim.racdes import nbiot_group_des
cap = []
orig = TX.solve_group_policy
def spy(case, items, lam, g, st, tech):
    r = orig(case, items, lam, g, st, tech)
    cap.append((case, items, lam, r)); return r
TX.solve_group_policy = spy
pol, ls = sys.argv[1], float(sys.argv[2])
res = run_case('CTRL-NBIOT', 'utility_wells', g_over=dict(dl_policy=pol), scen_over=dict(load_scale=ls))
print('engine on_time', round(res['pdr_deadline'], 4), 'causes', {k: round(v, 4) for k, v in res['causes'].items() if v > 0.001})
cap.sort(key=lambda c: -len(c[1]))
out = []
for case, items, lam, r in cap[:4]:
    L = len(r['al']); u = sum(1 - a for a in r['al'])
    rr = TX.solve_group(case, items, lam, case.g, case.st, case.tech, u, case.g.get('dl_policy', 'ce_barring'))
    acq = [x for x in items if x.get('acq')]
    nb = [x for x in acq if rr['al'][x['l0']] > 0]; succ_fp = sum(x['_pa'] / rr['al'][x['l0']] for x in nb) / len(nb)
    d = nbiot_group_des(case, items, lam, rr, horizon_s=float(sys.argv[3]))
    row = dict(n_items=len(items), lam=round(lam, 3), barred_fp=round(1 - sum(rr['al'][x['l0']] for x in acq) / len(acq), 4), barred_des=round(d['barred'], 4),
               succ_fp=round(succ_fp, 4), succ_des=round(d['access_success'], 4) if d['access_success'] is not None else None,
               pc_fp=[round(p, 4) for p in rr['pc']], pc_des=[None if p is None else round(p, 4) for p in d['pc']],
               rho_fp=round(rr['rho_dl_c'], 4), rho_des=round(d['rho_dl'], 4), w_fp=round(rr['w_dl'], 4), w_des=round(d['w_dl'], 4), n_des=d['n_msgs'], pd=round(rr['pd'], 4))
    print(json.dumps(row)); out.append(row)
json.dump(out, open(f'extval_rach_replay_{pol}_{int(ls)}.json', 'w'))
