import math, json
from ntnsim import access as A, phy as P
from ntnsim.rng import Rng
fr = P.lrfhss_frame("DR8", 10)          # 10-byte PHY payload as in Lin and Alouini
th, tf, C = P.LRFHSS_TH_S, P.LRFHSS_TF_S, 280
Nh, Nf, need = fr["nh"], fr["nf"], fr["need"]
def analytic(lam):
    lh, lf = Nh * lam, Nf * lam
    Ah = 2 * lh * th + lf * (th + tf); Af = 2 * lf * tf + lh * (th + tf)
    Ph = 1 - (1 - (1 - 1 / C) ** max(Ah - 1, 0)) ** Nh
    po = (1 - 1 / C) ** max(Af - 1, 0)
    Pf = 1 - sum(math.comb(Nf, k) * po ** k * (1 - po) ** (Nf - k) for k in range(need))
    return Ph * Pf
pool = A_pool = [1.0] * 100
out = []
for lam in [1, 3, 10, 30, 60, 100, 150, 200, 300]:   # packets per second offered to one 137 kHz channel
    rng = Rng(5); ok = 0; n = 20000
    for _ in range(n):
        r = A.lrfhss_attempt_packet(rng, 30.0, fr, 1.0, lam, pool, capture_db=1e9, fade_k_db=False,
                                    n_grids=C // fr["grid"], coh_s=1.0, fades={}, t_start=0.0)
        ok += r[0]
    out.append((lam, ok / n, analytic(lam)))
    print(lam, round(ok / n, 4), round(analytic(lam), 4))
print(fr)
json.dump(out, open('extval_lrfhss.json', 'w'))
