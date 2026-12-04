"""Usage: PYTHONPATH=. python3 scripts/retx_capacity.py CTRL-LRFHSS <NbTrans>  (confirmed service capacity, 3 seeds)."""
import sys, json, time
from ntnsim.analysis import capacity
st, nb = sys.argv[1], int(sys.argv[2])
t=time.time()
r=capacity(st,'utility_wells',seeds=[20261122,20261123,20261124],metrics=("service",),ci=False,check_load=False,dev_hi=2e4,iters=10,
           key="pdr_confirmed_deadline",g_over=dict(lora_nbtrans=nb))
sv=r['service']; print(json.dumps(dict(st=st,nb=nb,km2=sv['devices_per_km2'],per=sv.get('per_seed_devices_per_km2'),t=round(time.time()-t))))
