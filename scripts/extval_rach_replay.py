"""Event-level replay of every NB-IoT group solved by the access/downlink fixed point (v1.11).
Usage: PYTHONPATH=. python3 scripts/extval_rach_replay.py <ac_barring|uniform|rar_priority|ce_barring> <density_km2> [msgs_per_group]
Each group with at least 20 link records is replayed for about msgs_per_group arrivals; results are weighted by
the group's share of the Monte Carlo messages. Policy parameters (barring fractions, drops) come from the fixed
point; arrivals, occasions, collisions, response queueing in arrival order, windows, Msg3 and contention
resolution, backoff and escalation are simulated."""
import sys, json, time
import ntnsim.txn as TX
from ntnsim.engine import run_case, Case
from ntnsim.racdes import nbiot_group_des
pol, km2 = sys.argv[1], float(sys.argv[2])
target = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
cap = []
orig = TX.solve_group_policy
def spy(case, items, lam, g, st, tech):
    r = orig(case, items, lam, g, st, tech)
    cap.append((case, items, lam, r)); return r
TX.solve_group_policy = spy
c0 = Case('CTRL-NBIOT', 'utility_wells')
d0 = c0.devices_in_cell(45.0)[0] / c0.cell_area(45.0)
res = run_case('CTRL-NBIOT', 'utility_wells', g_over=dict(dl_policy=pol), scen_over=dict(load_scale=km2 / d0))
rows, wsum = [], 0
agg = dict(fp=0.0, des=0.0, rho_fp=0.0, rho_des=0.0, late_fp=0.0, late_des=0.0, bar_fp=0.0, bar_des=0.0)
t0 = time.time()
for case, items, lam, r in cap:
    if len(items) < 20:
        continue
    acq = [x for x in items if x.get('acq')]
    if not acq:
        continue
    nb = [x for x in acq if r['al'][x['l0']] > 0]
    succ_fp = sum(x['_pa'] / r['al'][x['l0']] for x in nb) / len(nb) if nb else 0.0
    bar_fp = 1 - sum(r['al'][x['l0']] for x in acq) / len(acq)
    horizon = max(200.0, target / max(lam, 1e-6))
    d = nbiot_group_des(case, items, lam, r, horizon_s=horizon, warm_s=0.1 * horizon)
    w = len(items)
    row = dict(n=w, lam=lam, b=r.get('b'), succ_fp=succ_fp, succ_des=d['access_success'], rho_fp=r['rho_dl_c'], rho_des=d['rho_dl'],
               pl_fp=r.get('pl'), late_des=d['late'], bar_fp=bar_fp, bar_des=d['barred'], pc_fp=r['pc'], pc_des=d['pc'],
               w_fp=r['w_dl'], w_des=d['w_dl'], inversions=d['inversions'])
    rows.append(row)
    if d['access_success'] is not None:
        wsum += w
        agg['fp'] += w * succ_fp; agg['des'] += w * d['access_success']
        agg['rho_fp'] += w * r['rho_dl_c']; agg['rho_des'] += w * d['rho_dl']
        agg['bar_fp'] += w * bar_fp; agg['bar_des'] += w * d['barred']
for k in agg:
    agg[k] /= max(wsum, 1)
worst = max(rows, key=lambda x: abs((x['succ_des'] or 0) - x['succ_fp']))
out = dict(policy=pol, density_km2=km2, engine_on_time=res['pdr_deadline'], groups=len(rows), weighted=agg,
           max_abs_succ_diff=abs((worst['succ_des'] or 0) - worst['succ_fp']), worst=worst,
           inversions=sum(x['inversions'] for x in rows), rows=rows, secs=round(time.time() - t0))
json.dump(out, open(f'extval_rach_replay_{pol}_{km2:g}.json', 'w'), default=str)
print(json.dumps({k: out[k] for k in ['policy', 'density_km2', 'engine_on_time', 'groups', 'weighted', 'max_abs_succ_diff', 'inversions', 'secs']}))
