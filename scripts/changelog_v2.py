"""Write the v2.0.0 CHANGELOG entry and README headline table from frozen/chrono_v2.json."""
import json

C = json.load(open("frozen/chrono_v2.json"))


def cap(k, d=2):
    x = C[k]
    ci = x["ci95"]
    if x["n"] >= 5 and ci[0] is not None:
        return "%.*f [%.*f, %.*f]" % (d, x["mean"], d, ci[0], d, ci[1])
    return "%.*f (range %.*f to %.*f, %d seeds)" % (d, x["mean"], d, min(x["per_seed"]), d, max(x["per_seed"]), x["n"])


def rat(a, b):
    r = C["ratios"]["%s/%s" % (a, b)]
    return "%.2f [%.2f, %.2f]" % (r["ratio"], r["ci95"][0], r["ci95"][1])


rows = [("CTRL-LRFHSS uplink capacity", cap("lr")),
        ("CTRL-NBIOT uplink capacity, standard access barring", cap("nb_ac")),
        ("CTRL-NBIOT uplink capacity, no barring", cap("nb_none")),
        ("Ratio NB-IoT / LR-FHSS, barring", rat("nb_ac", "lr")),
        ("Ratio NB-IoT / LR-FHSS, no barring", rat("nb_none", "lr")),
        ("CTRL-NBIOT confirmed capacity, barring", cap("nb_ac_confirmed")),
        ("CTRL-LRFHSS confirmed capacity, NbTrans 1 / 3 / 8", "%s / %s / %s" % (cap("lr_conf1"), cap("lr_conf3"), cap("lr_conf8"))),
        ("Confirmed ratio, NbTrans 1 / 3 / 8", "%s / %s / %s" % (rat("nb_ac_confirmed", "lr_conf1"), rat("nb_ac_confirmed", "lr_conf3"),
                                                                rat("nb_ac_confirmed", "lr_conf8"))),
        ("OP-LB-NBIOT uplink capacity, barring / no barring", "%s / %s" % (cap("op_nb_ac"), cap("op_nb_none"))),
        ("OP-LB-LTEM uplink capacity, barring / no barring", "%s / %s" % (cap("op_ltem_ac", 1), cap("op_ltem_none", 1)))]
table = "| Quantity (utility wells, first visibility, devices/km²) | v2.0.0 |\n|---|---|\n" + "\n".join(
    "| %s | %s |" % r for r in rows)
entry = """## v2.0.0 (paper version 18): chronological cell simulators

Every load-dependent result now comes from two chronological simulators of the beam cell that serves the reference site, written in C (`ntnsim/csrc/cellsim.c`, `ntnsim/csrc/lorasim.c`) and driven from Python (`ntnsim/cellsim.py`, `ntnsim/lorasim.py`). One run covers the 24 h arrival window plus a 1 h warm-up; every message of the day is simulated (about 2.4 million at the NB-IoT control capacity).

* **NB-IoT / LTE-M** (`cellsim`): message starts from the release profile of the executed schedules; devices from a library of 1600 link realisations per degree of elevation; NPRACH occasions per coverage level; contention resolved by Msg3 among every device that decoded the response (TR 37.868 practice); response jobs reach one FIFO downlink server shared with grants and final messages; responses sent only if their control ends inside the legal window (10 NPDCCH periods of Rmax x G, G = 8: 80 ms / 320 ms / 2.56 s; LTE-M 0.4 s); contention-resolution timer; backoff and level escalation; uplink pool of 48 x 3.75 kHz units (LTE-M 6 PRBs) with greedy earliest-start scheduling; EDT first transmission on the response grant; later HARQ attempts need downlink grants; chase combining on block fading; final message with re-sends; energy ledger on the same timeline; standard NB-IoT access barring (TS 36.331 5.3.3.14: ab-PerNRSRP thresh2/thresh1 with the NPRACH-level restriction, access-class bitmap) driven by a closed-loop controller (5.12 s updates, rotating classes, deferral with 16 s re-checks).
* **LR-FHSS** (`lorasim`): every transmission on the air at its actual time with its own grid, hop sequence, power and fading; the gateway decodes each element against every overlapping co-channel element (time-weighted SIR, 6 dB capture, 4 dB SNR) and half-duplex blanking; confirmed mode with one acknowledgement transmitter per cell (reservation calendar, RX1 then RX2), every received copy acknowledged, NbTrans retransmissions after RETRANSMIT_TIMEOUT U(1,3) s (TS001-1.0.4) at their actual times.
* **Estimand**: messages starting in step k weighted by 1/N_c(k), so the weighted delivery is that of a device at the site (the Monte Carlo model's pdr_deadline).
* **Capacity**: delivery-versus-load curves on a grid, first crossing of 0.9 interpolated per seed, Student-t over seeds, seed-paired log-ratio intervals, equivalence margin +-10 % (`scripts/chrono_capacity.py`).
* **Checks** (`scripts/validate_chrono.py`, 21): no FIFO or window violation over millions of downlink jobs, preamble sharing equal to its exact expectation, LR-FHSS receiver against the closed form of Ullah et al., agreement with the Monte Carlo model within 1 point at the scenario density, library-size convergence, conservation. Monte Carlo model: 67/67 checks.
* **Provenance**: `frozen/results_v2.json` (v1.9.1 results with every chronologically covered entry replaced and marked), `frozen/chrono_v2.json`, `frozen/chrono_runs/` (every run), `frozen/MANIFEST.json`.

@@TABLE@@

The v1.9.1 capacity ratios (1.70 with the idealised stationary barring, 0.90 without, 7.48 confirmed) are superseded. The Monte Carlo model also gains (v1.11, not used for any reported load-dependent number): legal response windows, Msg3 contention and access-class barring in the stationary fixed point, event-keyed streams and convergence diagnostics in the retransmission fixed point, time-ordered event replay in `racdes.nbiot_group_des`.

""".replace("@@TABLE@@", table)
old = open("CHANGELOG.md").read()
if "## v2.0.0" not in old:
    open("CHANGELOG.md", "w").write(old.replace("# Changelog\n\n", "# Changelog\n\n" + entry, 1))
json.dump(dict(table=table), open("/tmp/changelog_table.json", "w"))
print(table)
