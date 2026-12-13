"""Update README.md for release 2.0.0 (run after scripts/changelog_v2.py)."""
import json
import re

t = json.load(open("/tmp/changelog_table.json"))["table"]
s = open("README.md").read()
head_end = s.index("## Downlink (v1.7)")
new_head = """# ntnsim v2.0.0: Operator 3GPP IoT-NTN vs IoT-only LoRaWAN NTN over LEO

Code and frozen results for the paper

> A. Elnashar, "Operator-Led 3GPP IoT-NTN Versus IoT-Only LoRaWAN Direct-to-Satellite Networks: A LEO Simulation Study," submitted to *IEEE Open Journal of the Communications Society*, 2026.

Every number, table and figure in the paper comes from `frozen/results_v2.json`: the Monte Carlo results of release 1.9.1 (`frozen/results.json`) with every entry that the chronological cell simulators of release 2.0.0 cover replaced and marked (`source = "chronological v2.0"`). `frozen/MANIFEST.json` gives, for every result file, the generating commit, stacks, scenarios, seeds, overrides and checks; `frozen/chrono_runs/` holds every chronological run. All presets are illustrative system classes, not any operator's deployment, and no measured network data is used.

## Repository layout

| Path | Content |
|---|---|
| `ntnsim/` | Simulator package: Monte Carlo model (standard library only) and the chronological cell simulators (`csrc/cellsim.c`, `csrc/lorasim.c`, compiled with gcc on first use; drivers `cellsim.py`, `lorasim.py`) |
| `NTN_IoT_Operator_vs_LoRaWAN_Simulator.ipynb` | Self-contained Colab notebook, executed on the frozen results |
| `frozen/` | `results_v2.json` (paper), `results.json` (v1.9.1 Monte Carlo), `chrono_v2.json` (chronological summary), `chrono_runs/`, `MANIFEST.json`, figures |
| `scripts/cellsim_curve.py`, `scripts/lorasim_curve.py` | Delivery-versus-load curves of the chronological simulators |
| `scripts/chrono_scenario_load.py`, `scripts/chrono_summary.py`, `scripts/chrono_capacity.py` | Scenario-load runs, summary and capacity estimation |
| `scripts/validate_chrono.py` | 21 checks of the chronological simulators |
| `scripts/run_batch.py` | Recomputes the Monte Carlo results (about 3.5 h of processor time) |
| `CHANGELOG.md` | Model history and stated limitations |

## Headline results (v2.0.0, chronological simulators)

""" + t + """

Intervals: Student-t 95 % over independent replications (ten unless stated); ratios are seed-paired log-ratio intervals. Without access control LR-FHSS carries more devices than NB-IoT on the same satellite, allocation, power and transmit policy; with the standard NB-IoT access barring NB-IoT carries more. Neither ratio is within +-10 % of one. For confirmed delivery NB-IoT carries several times as many devices, because one satellite transmitter must send every LoRaWAN acknowledgement at a fixed instant.

## Chronological cell simulators (v2.0)

One satellite beam cell over the 24 h arrival window (plus 1 h warm-up), every message of the day:

- **NB-IoT / LTE-M** (`cellsim`): NPRACH occasions per coverage level; contention resolved by Msg3; response jobs on one FIFO downlink shared with grants and final messages; responses sent only if their control ends inside the legal window; contention-resolution timer, backoff, level escalation; uplink unit pool with earliest-start scheduling; EDT; HARQ with grants; standard access barring (ab-PerNRSRP and access-class bitmap) under a closed-loop controller.
- **LR-FHSS** (`lorasim`): every transmission on the air with its own grid, hops, power and fading; decoding against the actual overlapping elements; confirmed mode with one acknowledgement transmitter (RX1, RX2) and NbTrans retransmissions at their actual times.

```
from ntnsim import cellsim, lorasim
cellsim.run("CTRL-NBIOT", "utility_wells", scale=12.0 / 0.05, seed=20261122, barring="ac")
lorasim.run("CTRL-LRFHSS", "utility_wells", scale=11.0 / 0.05, seed=20261122, confirmed=True, nbtrans=3)
```

"""
s = new_head + s[head_end:]
s = s.replace("python3 -c \"from ntnsim import validate; validate.run()\"     # 67 checks",
              "python3 -c \"from ntnsim import validate; validate.run()\"     # 67 checks (Monte Carlo model)\n"
              "PYTHONPATH=. python3 scripts/validate_chrono.py out.json        # 21 checks (chronological simulators)")
s = s.replace("## Validation (65 checks, all pass)", "## Validation (67 Monte Carlo checks and 21 chronological checks, all pass)")
s = s.replace("Not modelled: symbol-level cell acquisition and control decoding; acknowledgement-triggered retransmissions; ",
              "Not modelled: symbol-level cell acquisition and control decoding; NPDCCH search-space timing; ")
open("README.md", "w").write(s)
print("README updated")
