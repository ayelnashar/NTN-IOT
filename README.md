# ntnsim v2.1.0: Operator 3GPP IoT-NTN vs IoT-only LoRaWAN NTN over LEO

Code and frozen results for the paper

> A. Elnashar, "Operator-Led 3GPP IoT-NTN Versus IoT-Only LoRaWAN Direct-to-Satellite Networks: A LEO Simulation Study," submitted to *IEEE Open Journal of the Communications Society*, 2026.

Every number, table and figure in the paper comes from `frozen/results_v2.json`: the Monte Carlo results of release 1.9.1 (`frozen/results.json`) with every load-dependent entry replaced by the chronological cell simulators of releases 2.0.0 and 2.1.0 and marked (`source = "chronological v2.0"` or `"chronological v2.1"`). `frozen/MANIFEST.json` gives, for every result file, the generating commit, stacks, scenarios, seeds, overrides and checks; `frozen/chrono_runs/` and `frozen/chrono_runs_v21/` hold every chronological run. All presets are illustrative system classes, not any operator's deployment, and no measured network data is used.

## Repository layout

| Path | Content |
|---|---|
| `ntnsim/` | Simulator package: Monte Carlo model (standard library only) and the chronological cell simulators (`csrc/cellsim.c`, `csrc/lorasim.c`, compiled with gcc on first use; drivers `cellsim.py`, `lorasim.py`) |
| `NTN_IoT_Operator_vs_LoRaWAN_Simulator.ipynb` | Self-contained Colab notebook, executed on the frozen results |
| `frozen/` | `results_v2.json` (paper), `results.json` (v1.9.1 Monte Carlo), `chrono_v2.json` and `chrono_v21.json` (chronological summaries), `chrono_runs/`, `chrono_runs_v21/`, `MANIFEST.json`, figures |
| `scripts/cellsim_curve.py`, `scripts/lorasim_curve.py` | Delivery-versus-load curves of the chronological simulators |
| `scripts/chrono_scenario_load.py`, `scripts/chrono_summary.py`, `scripts/chrono_capacity.py` | Scenario-load runs, summary and capacity estimation |
| `scripts/chrono_v21_runs.py`, `scripts/chrono_summary_v21.py`, `scripts/merge_results_v2.py` | v2.1 runs of every stack, summary and merge into `results_v2.json` |
| `scripts/validate_chrono.py`, `ntnsim/lrref.py` | 36 checks of the chronological simulators; independent brute-force LR-FHSS receiver |
| `scripts/run_batch.py` | Recomputes the Monte Carlo results (about 3.5 h of processor time) |
| `CHANGELOG.md` | Model history and stated limitations |

## Headline results (chronological simulators)

Delivery at the scenario load (v2.1.0):

| Stack (utility wells, scenario load) | Uplink | Confirmed | Disaster uplink |
|---|---|---|---|
| OP-LB-NBIOT | 98.2 % | 98.0 % | 26.7 % |
| OP-MSS-NBIOT | 66.6 % | 66.5 % | 0.4 % |
| IO-ISM-LRFHSS | 28.8 % | 1.6 % | 0.0 % |
| IO-SBAND-LRFHSS-HP | 86.6 % | 57.9 % | 8.2 % |
| CTRL-NBIOT | 98.1 % | 97.9 % | 27.5 % |
| CTRL-LRFHSS | 99.7 % | 97.8 % | 46.9 % |
| CTRL-LORA-SF12 | 75.8 % | 74.7 % | 0.0 % |
| CTRL-SS-NBIOT | 82.7 % | 82.5 % | 2.8 % |
| CTRL-SS-LRFHSS | 85.0 % | 79.9 % | 11.0 % |

Capacity on the large array (v2.0.0, unchanged in v2.1.0):

| Quantity (utility wells, first visibility, devices/km²) | v2.0.0 |
|---|---|
| CTRL-LRFHSS uplink capacity | 10.88 [10.87, 10.90] |
| CTRL-NBIOT uplink capacity, standard access barring | 12.76 [12.61, 12.91] |
| CTRL-NBIOT uplink capacity, no barring | 9.12 [8.95, 9.29] |
| Ratio NB-IoT / LR-FHSS, barring | 1.17 [1.16, 1.19] |
| Ratio NB-IoT / LR-FHSS, no barring | 0.84 [0.82, 0.85] |
| CTRL-NBIOT confirmed capacity, barring | 12.64 [12.49, 12.79] |
| CTRL-LRFHSS confirmed capacity, NbTrans 1 / 3 / 8 | 2.70 [2.68, 2.71] / 4.37 [4.36, 4.38] / 4.77 [4.75, 4.79] |
| Confirmed ratio, NbTrans 1 / 3 / 8 | 4.65 [4.56, 4.74] / 2.87 [2.81, 2.93] / 2.63 [2.58, 2.68] |
| OP-LB-NBIOT uplink capacity, barring / no barring | 12.91 [12.75, 13.07] / 9.12 [8.86, 9.38] |
| OP-LB-LTEM uplink capacity, barring / no barring | 60.6 (range 60.2 to 61.0, 3 seeds) / 42.1 (range 41.3 to 42.7, 3 seeds) |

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

## Downlink (v1.7)

The downlink is modelled for every stack (`ntnsim/downlink.py`, `ntnsim/txn.py`).

- Link budget: satellite EIRP density from 3GPP TR 36.763 Set 4 (small satellites, fixed EIRP) or the array aperture gain at the downlink frequency plus an assumed 8.5 dBW/MHz RF density (arrays); each device's uplink realisation re-evaluated at the downlink frequency in the same physical direction with the downlink beamwidth; co-channel beams at reuse 3. The model reports the RF power needed to light every beam of the footprint (about 21 kW for NB-IoT, 126 kW for LTE-M at the assumed density).
- 3GPP: declared NB-IoT and LTE-M configurations; control and shared channels with a gap anchored at the NPDSCH reference point (TBS 680, 8 subframes, 128 repetitions, -14.7 dB) for the active beta; assumed acquisition limit -14.7 dB (non-acquired devices send no preamble); initial coverage level from the downlink measurement, three attempts per level, five in total, NPRACH and RAR moving together; one RAR MAC PDU per non-empty occasion and level with one RAR per distinct detected preamble (binomial occupancy), split at the maximum TBS; the RAR carries the first grant; grants for later attempts and a final message, re-sent up to 4 times with repetitions doubled up to R_max; downlink load with every re-send; one fixed point for access, uplink admission and downlink load; downlink admission by access barring per coverage level (default), uniform or RAR-priority (stress); one absolute event timeline per device for uplink fading, downlink decoding and the energy ledger.
- LoRaWAN devices are Class A: after every uplink copy they open RX1 and, without a valid downlink in RX1, RX2, each empty window costing its preamble-detection time at its own rate (v1.9)
- LoRaWAN confirmed mode: one acknowledgement transmitter per cell as a stationary on-off calendar (loss system, window-specific duty budgets); RX1 with the EU868 mapping on the uplink channel at 25 mW and 1 % in the ISM band (it does not close), RX2 at the configured rate; RX1 at the configured rate in licensed bands; joint LR-FHSS decode-and-blanking mask on the same calendar for half-duplex ISM gateways; acknowledgement demand from the uplinks that survive; acknowledgement must end inside the contact.

`g_over=dict(downlink=False)` reproduces v1.5.1 exactly.

## Quick start

```
pip install -r requirements.txt
python3 -c "from ntnsim import validate; validate.run()"     # 67 checks (Monte Carlo model)
PYTHONPATH=. python3 scripts/validate_chrono.py out.json        # 36 checks (chronological simulators)
python3 scripts/run_batch.py                                 # full recomputation
```

Or open the notebook in Colab; it writes the package itself and loads `frozen/results_v2.json` (set `use_frozen = False` in `scripts/build_notebook.py` to recompute instead).

## Model overview
A simulator comparing hypothetical architectures that represent two ways of delivering the same IoT service from low Earth orbit. The presets are illustrative system classes, not any operator's deployment. Two delivery metrics: uplink reception at the satellite (transparent payload: at the gateway), and confirmed delivery with the downlink acknowledgement.

| Model | Stacks | Spectrum | Satellite class (illustrative) |
|---|---|---|---|
| Operator-led 3GPP | `OP-LB-NBIOT`, `OP-LB-LTEM` | Operator 800 MHz (B20) reused from space | 223 m² direct-to-device array, 120 sats, 520 km |
| Operator via MSS partner | `OP-MSS-NBIOT` | L-band MSS | 5 dBi smallsat, 32 sats, 500 km |
| IoT-only LoRaWAN | `IO-ISM-LRFHSS`, `IO-ISM-LORA-SF10`, `IO-ISM-LORA-SF12` | ISM 868 MHz (licence-exempt device, non-protected satellite) | 5 dBi smallsat, 16 sats, 550 km |
| IoT-only LoRaWAN, licensed | `IO-SBAND-LRFHSS` (LR1120, +11.5 dBm), `IO-SBAND-LRFHSS-HP` (+27 dBm module) | S-band MSS | 5 dBi smallsat, 64 sats, 550 km |
| Control (air interface only) | `CTRL-NBIOT`, `CTRL-LRFHSS`, `CTRL-LORA-SF12` | 847 MHz, same satellite, 22 dBm and first-visibility transmit policy for all | 223 m² array, 120 sats |

Scenarios (UAE defaults, all values illustrative): remote utility wells, agriculture and water metering, logistics on highways, urban disaster fallback with the terrestrial network down.

## Comparison dimensions

| Dimension | Function | Method |
|---|---|---|
| Path loss | `analysis.path_loss_curve` | FSPL + TR 38.811 LOS/NLOS clutter and shadowing |
| Link budget | `analysis.link_budget` | Itemised: EIRP, FSPL, clutter, G, G/T, kT, interference, C/N0, required C/N0, margin, MAPL, MCL |
| Coverage | `analysis.coverage_curve`, `time_coverage` | P(link closes) per elevation (closed form); fraction of day at the site |
| Cell radius | `analysis.cell_radius` | Cell radius: beam spot (arrays) or whole footprint above the 10° mask, the contention population (broad-beam satellites); service radius: where the link closes with 90 % probability |
| Interference | `analysis.noise_rise_vs_density`, engine | Aggregate ISM SRD and co-channel terrestrial UE density integrated over the footprint |
| Throughput | `report` (throughput vs elevation), `analysis.goodput_curve` | Link-adapted rate (3GPP) or fixed PHY rate (LoRa/LR-FHSS); delivered goodput vs load |
| Capacity | `analysis.capacity` | Service capacity (>= 90 % on time, all failures counted) and contention capacity (conditional); mean over independent replications of the whole estimation, Student-t 95 % interval (10 replications in the reference scenario) |
| Scheduler comparison | `refsched.reference_scheduler` | Exploratory chronological policy comparison (not a validation of the engine queue) |
| Delivery, latency | `engine.run_case` | Monte Carlo over real pass geometry; waiting for coverage, access, deadline |
| Energy | `energy` | Per-message state timeline; battery life |
| Sensitivity | `report.run_extras` | One assumption changed at a time |

## Validation (67 Monte Carlo checks and 36 chronological checks, all pass)

LoRa time on air matches the TTN airtime calculator to within 0.05 ms for SF7 to SF12; LoRa SF12 sensitivity matches the SX1276 datasheet (−137 dBm); Monte Carlo LoRa matches pure ALOHA; Monte Carlo LR-FHSS matches the Ullah et al. (IEEE WCL 2022) closed form; NPRACH collision model matches a direct preamble-selection simulation; propagated geometry matches the TR 38.811 slant-range formula; array gains match published estimates for 64 m² and 223 m² apertures at 850 MHz; NB-IoT and LTE-M MCL reproduce 164 dB (23 dBm, NF 3 dB) and 155.7 dB (20 dBm, NF 5 dB) at their stated assumptions (by construction, consistency only); LR-FHSS airtime follows the RP002-1.0.5 hop structure; satellite patterns conserve energy (v1 did not); RACH configurations are valid; Walker and censored-gap handling; v1.4 adds regression tests for the message chronology (no transmission after deadline or contact end, profile conservation, beam hopping), LR-FHSS branch continuity in six regimes, tiered admission accounting, per-TB HARQ, coherence-correlated HARQ, the S.1528 back lobe, capacity-interval coverage on a known crossing, and engine vs reference scheduler; v1.6/v1.7 add the downlink anchor in both calibrations, the acknowledgement-transmitter limits and calendar occupancy, co-channel geometry symmetry, the joint LR-FHSS decode-and-blanking mask (review probe R5), re-send repetition limits (probe R3), the RAR distinct-preamble count and PDU split, the coverage-level chain, delivery ordering invariants and exact reproduction of v1.5.1 with the downlink off. Several checks are internal-consistency tests; independent link-level and measurement benchmarks are Phase 3.

## What is assumed, and what is not modelled

Assumed (exposed as parameters): satellite and constellation presets; ISM transmitter activity seen from orbit (low 1e-4, medium 1e-3, high 1e-2 per km²); LR-FHSS SNR thresholds (4 / 7 dB); LoRa and LR-FHSS Doppler tolerances; NPRACH repetition mapping; NB-IoT repetition efficiency beta 0.5 (hardware-inspired sensitivity; beta 1 reproduces the link-level anchor); LTE-M continuous Eb/N0 model with a 300 kbit/s cap (legacy model; no cap applies to the NB-IoT table model); protocol overhead; device current profiles; polarisation loss 3 dB; scintillation allowance 1 dB; transmit policy (first visibility for operator and control stacks; wait for 30° elevation for IoT-only stacks; both evaluated for every control). TR 38.811 clutter tables are S-band values used at sub-GHz.

Phase 2 (v1.2) added event-driven traffic, NB-IoT TBS/RU/repetition tables with two documented calibrations, packet-level LR-FHSS hopping grids, scan broadening and optional finite beams, equal-infrastructure smallsat controls and spectral efficiency, symmetric frequency-offset limits and a TR 38.811 nearest-angle mode. Phase 3 items are listed in CHANGELOG.

Not modelled: symbol-level cell acquisition and control decoding; NPDCCH search-space timing; feeder links and gateway availability; satellite downlink interference into terrestrial users; J2 and drag; inter-satellite handover within a message; NB-IoT HARQ at physical-layer detail; LR-FHSS onboard demodulator limits (an optional cap can be added); economics are a template with no prices (fill in quotes).

The operator low-band stacks assume large direct-to-device arrays and a 120-satellite constellation, while the IoT-only stacks assume 16 to 64 small satellites. Results therefore compare **hypothetical architectures**, in which infrastructure scale, spectrum and technology are confounded. The control stacks compare the configured protocol stacks on matched infrastructure: device profiles, noise figures, retry budgets, admission control and usable spectrum slices (180, 137 and 125 kHz) still differ; the sensitivity analysis shows how far each assumption moves the result. Equal-spectrum and equal-infrastructure controls are Phase 2. B20 reuse from space is a hypothetical configuration: B20 is not an NTN band in TS 36.102.

## Citation

See `CITATION.cff`. Please cite the paper when using the simulator.

## License

MIT, see `LICENSE`.
