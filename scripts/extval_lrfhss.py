"""LR-FHSS packet-level receiver against the header/fragment collision analysis of Lin and Alouini (2025, Eqs. 14-17)
and Ullah et al. (2022), pure-collision setting (no capture, no fading, SNR above threshold), DR8, 280 channels.
Runs the 10-byte PHY payload of Lin and Alouini and the 33-byte payload of the utility scenario (20 B + 13 B
LoRaWAN overhead), with the receiver's shorter last fragment and with the last fragment padded to 102.4 ms,
over 1 to 150 packets/s per 137 kHz channel (the 99th percentile of the offered rate at the LR-FHSS capacity is
about 116 packets/s). Usage: PYTHONPATH=. python3 scripts/extval_lrfhss.py [n_packets]"""
import sys, math, json
from ntnsim import access as A, phy as P
from ntnsim.rng import Rng
n = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
th, tf, C = P.LRFHSS_TH_S, P.LRFHSS_TF_S, 280
def analytic(fr, lam):
    Nh, Nf, need = fr["nh"], fr["nf"], fr["need"]
    lh, lf = Nh * lam, Nf * lam
    Ah = 2 * lh * th + lf * (th + tf); Af = 2 * lf * tf + lh * (th + tf)
    Ph = 1 - (1 - (1 - 1 / C) ** max(Ah - 1, 0)) ** Nh
    po = (1 - 1 / C) ** max(Af - 1, 0)
    Pf = 1 - sum(math.comb(Nf, k) * po ** k * (1 - po) ** (Nf - k) for k in range(need))
    return Ph * Pf
out = []
for pl in (10, 33):
    for pad in (False, True):
        fr = dict(P.lrfhss_frame("DR8", pl))
        if pad:
            fr["t_last_s"] = tf
            fr["toa"] = fr["nh"] * th + fr["nf"] * tf
        for lam in (1, 10, 20, 30, 45, 60, 80, 100, 120, 150):
            rng = Rng(5); ok = 0
            for _ in range(n):
                ok += A.lrfhss_attempt_packet(rng, 30.0, fr, 1.0, lam, [1.0] * 100, capture_db=1e9, fade_k_db=False,
                                              n_grids=C // fr["grid"], coh_s=1.0, fades={}, t_start=0.0)[0]
            row = dict(payload=pl, padded=pad, nf=fr["nf"], pkts_per_s=lam, receiver=ok / n, analysis=analytic(fr, lam))
            out.append(row); print(row, flush=True)
json.dump(out, open("extval_lrfhss.json", "w"), indent=1)
