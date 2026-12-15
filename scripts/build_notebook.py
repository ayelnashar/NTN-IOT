"""Build the self-contained Colab notebook from the ntnsim package.
Run from the repository root: python3 scripts/build_notebook.py
"""
"""Builds the self-contained Colab notebook from the package sources."""
import json
import os

MODULES = ["rng", "geometry", "antenna", "channel", "phy", "nbiot", "interference", "access", "energy", "downlink", "txn",
           "retx", "racdes", "economics", "presets", "engine", "analysis", "refsched", "report", "validate", "figures",
           "cellsim", "lorasim", "lrref"]
CSRC = ["cellsim.c", "lorasim.c"]


def md(s):
    return dict(cell_type="markdown", metadata={}, source=s.strip("\n").splitlines(True))


def code(s, hidden=False):
    meta = {"cellView": "form"} if hidden else {}
    return dict(cell_type="code", metadata=meta, execution_count=None, outputs=[],
                source=s.strip("\n").splitlines(True))


cells = [md("""
# Operator 3GPP IoT-NTN vs IoT-only LoRaWAN NTN: LEO simulator (ntnsim v2.2.0, the version used in the paper)

**Two parts.** A Monte Carlo model of geometry, links, coverage, interference and energy, and two chronological cell simulators in C (`ntnsim/csrc`, compiled on first use with gcc) that follow every message of a day through random access, the downlink, the LoRaWAN receiver and the acknowledgement transmitter. Every load-dependent result of the paper (delivery, latency, energy, capacity, sensitivities) comes from the chronological simulators; the Monte Carlo model supplies their links and the link-level results.

**What it compares.** The same IoT scenarios served by hypothetical architectures representing two business models (infrastructure scale, spectrum and technology are confounded in the main stacks; the control stacks and sensitivity analysis separate them):

* **Operator-led 3GPP IoT-NTN**: NB-IoT / LTE-M NTN with the operator's 800 MHz (B20) spectrum reused from large direct-to-device arrays, or via an MSS partner in L-band.
* **IoT-only / non-operator LoRaWAN NTN**: LR-FHSS or LoRa on small LEO satellites, in ISM 868 MHz (licence-exempt devices, non-protected satellite assignments) or licensed S-band.
* **Same-band control**: NB-IoT, LR-FHSS and LoRa on the same satellite, band and transmit power, so only the air interface differs.

**Comparison dimensions.** Path loss, itemised link budget, link margin, coverage probability, cell and service radius, time coverage at the site, interference (ISM noise rise, co-channel terrestrial UEs), per-device throughput, goodput versus load, capacity per cell and per km², delivery within deadline, latency, energy per message and battery life, plus a sensitivity analysis.

**Two delivery metrics.** `pdr_deadline` is uplink reception at the satellite (transparent payload: at the gateway); for 3GPP stacks the random-access response (which carries the first grant), every later uplink grant and the final message are downlink messages that gate it, on one executed timeline per device. `pdr_confirmed_deadline` also requires the acknowledgement before the deadline (LoRaWAN: confirmed mode with RX1/RX2 windows, one transmitter calendar with duty budgets, and a half-duplex gateway in the ISM band). Ground-segment availability is not modelled.

**Read before using results.** Satellite and constellation presets are *illustrative classes*, not a specific operator's design. ISM activity levels, Doppler tolerances, LR-FHSS SNR thresholds and device current profiles are *assumptions* exposed as parameters. NB-IoT/LTE-M Eb/N0 and floor rates are *back-solved* to the 3GPP MCL targets. TR 38.811 clutter tables are S-band values applied at sub-GHz (extrapolation). Economic prices are left empty on purpose. Nothing here is a measurement.

Run the cells top to bottom. The first cell writes the `ntnsim` package (pure Python standard library; matplotlib only for figures).
""")]

src = ""
for m in MODULES:
    src += f"%%writefile ntnsim/{m}.py\n" if False else ""
cells.append(code("import os\nos.makedirs('ntnsim/csrc', exist_ok=True)\nopen('ntnsim/__init__.py','w').close()\nprint('package folder ready')"))
for m in MODULES:
    body = open(os.path.join("ntnsim", m + ".py")).read()
    cells.append(code(f"%%writefile ntnsim/{m}.py\n" + body, hidden=True))
for c_ in CSRC:
    cells.append(code(f"%%writefile ntnsim/csrc/{c_}\n" + open(os.path.join("ntnsim", "csrc", c_)).read(), hidden=True))

cells += [
    md("## 1. Validation against independent references"),
    code("""
import pandas as pd
from ntnsim import validate
v = pd.DataFrame(validate.run(log=lambda *a: None))
print(f"{v.passed.sum()} of {len(v)} checks pass")
v
"""),
    md("## 2. One case: one simulated day of one satellite cell, change any assumption"),
    code("""
#@title Case configuration { run: "auto" }
stack = "CTRL-NBIOT" #@param ["OP-LB-NBIOT","OP-LB-LTEM","OP-MSS-NBIOT","IO-ISM-LRFHSS","IO-ISM-LORA-SF10","IO-ISM-LORA-SF12","IO-SBAND-LRFHSS","IO-SBAND-LRFHSS-HP","CTRL-NBIOT","CTRL-LRFHSS","CTRL-LORA-SF12","CTRL-SS-NBIOT","CTRL-SS-LRFHSS","CTRL-SS-LORA-SF12"]
scenario = "utility_wells" #@param ["utility_wells","agri_water","logistics","disaster_urban"]
load_scale = 1.0 #@param {type:"number"}
seed = 20261122 #@param {type:"integer"}
access_barring = "ac" #@param ["ac","none"]
lorawan_confirmed = False #@param {type:"boolean"}
lorawan_nbtrans = 1 #@param {type:"integer"}
duty_rule = "hour" #@param ["hour","offtime"]
satellite = "(preset)" #@param ["(preset)","smallsat_patch","smallsat_deployable","d2d_array_64m2","d2d_array_223m2"]
constellation = "(preset)" #@param ["(preset)","iot_sparse","iot_dense","mss_mid","d2d_60","d2d_120"]
device_tx_dbm = -1 #@param {type:"slider", min:-1, max:27, step:1}
ism_activity = "(preset)" #@param ["(preset)","off","low","medium","high"]
tn_coexistence = "(preset)" #@param ["(preset)","dedicated","cochannel"]
tx_policy = "(preset)" #@param ["(preset)","first_visible","elev_threshold","best_in_pass"]
pol_loss_db = 3.0 #@param {type:"slider", min:0, max:3, step:0.5}
nbiot_calibration = "hardware" #@param ["hardware","link_level"]

so = {}
if satellite != "(preset)": so["sat"] = satellite
if constellation != "(preset)": so["const"] = constellation
if device_tx_dbm >= 0: so["ptx_dbm"] = float(device_tx_dbm)
if ism_activity != "(preset)": so["ism"] = ism_activity
if tn_coexistence != "(preset)": so["coexistence"] = tn_coexistence
if tx_policy != "(preset)": so["tx_policy"] = tx_policy
go = dict(pol_loss_db=pol_loss_db, nbiot_calibration=nbiot_calibration)
sco = {}
import pandas as pd
from ntnsim import engine, analysis as AN, cellsim as CS, lorasim as LS
tech = engine.Case(stack, scenario).tech
if tech in ("NBIOT", "LTEM"):
    r = CS.run(stack, scenario, load_scale, seed=seed, stack_over=so or None, g_over=go, barring=access_barring)
else:
    r = LS.run(stack, scenario, load_scale, seed=seed, stack_over=so or None, g_over=go, confirmed=lorawan_confirmed,
               nbtrans=lorawan_nbtrans, duty_mode=duty_rule)
keys = ["devices_in_cell_at_45", "devices_per_km2", "pdr_deadline", "pdr", "pdr_deadline_confirmed", "latency_p50_s",
        "latency_p95_s", "energy_per_msg_j", "n_counted", "expired_frac"]
display(pd.Series({k: r.get(k) for k in keys}, name=stack).to_frame())
print("Loss causes:", {k: round(v, 3) for k, v in r["causes"].items() if v})
"""),
    code("""
#@title Itemised link budget at one elevation
elevation_deg = 30 #@param {type:"slider", min:10, max:90, step:5}
lb = AN.link_budget(stack, scenario, elevation_deg, stack_over=so, scen_over=sco, g_over=go)
display(pd.DataFrame(lb["rows"], columns=["item","value","unit"]).round(2))
print(f"MAPL {lb['mapl_db']:.1f} dB   MCL {lb['mcl_db']:.1f} dB   margin {lb['margin_db']:.1f} dB")
print(AN.cell_radius(stack, scenario, stack_over=so, scen_over=sco, g_over=go))
print(AN.time_coverage(stack, scenario, stack_over=so, scen_over=sco, g_over=go))
"""),
    md("## 3. All stacks, one scenario (chronological simulation, one seed)"),
    code("""
#@title Comparison table
scenario_cmp = "utility_wells" #@param ["utility_wells","agri_water","logistics","disaster_urban"]
from ntnsim import report
rows = []
for s in report.ALL:
    c = engine.Case(s, scenario_cmp)
    if c.tech in ("NBIOT", "LTEM"):
        r = CS.run(s, scenario_cmp, 1.0, seed=20261122)
        conf = r["pdr_deadline_confirmed"]
    else:
        r = LS.run(s, scenario_cmp, 1.0, seed=20261122)
        conf = LS.run(s, scenario_cmp, 1.0, seed=20261122, confirmed=True)["pdr_deadline_confirmed"]
    cr = AN.cell_radius(s, scenario_cmp)
    rows.append(dict(stack=s, f_MHz=c.f / 1e6, coverage=c.cov["coverage_fraction"], cell_radius_km=cr["cell_radius_km"],
                     devices_in_cell=r["devices_in_cell_at_45"], pdr_deadline=r["pdr_deadline"], confirmed=conf,
                     latency_p50_s=r["latency_p50_s"], energy_J=r["energy_per_msg_j"]))
pd.DataFrame(rows).round(3)
"""),
    md("## 4. Frozen paper results\nEvery load-dependent number of the paper comes from `frozen/results_v22.json`, built by `scripts/build_results_v22.py` from the chronological runs of release 2.2.0 (`frozen/chrono_runs_v22/`); the build fails if any load-dependent entry lacks the v2.2 source. The link-level entries (`link_level`) come from the Monte Carlo model of release 1.9.1, which does not depend on load. Recomputing every chronological run takes about 14 h of processor time (`scripts/chrono_v22_runs.py`, `scripts/chrono_v21_runs.py`); the cells of section 3 run single days of each stack."),
    code("""
import os, json, urllib.request
os.makedirs("out", exist_ok=True)
SRC = "frozen/results_v22.json"
if not os.path.exists(SRC):      # outside the repository: fetch the frozen file of the paper version
    url = "https://raw.githubusercontent.com/ayelnashar/NTN-IOT/main/frozen/results_v22.json"
    urllib.request.urlretrieve(url, "out/results_v22.json"); SRC = "out/results_v22.json"
R = json.load(open(SRC))
print("model version", R["meta"]["model_version"], "| built by", R["meta"]["built_by"], "| commit", R["meta"].get("commit"))
"""),
    md("""## 5. Results
All numbers below are simulated outputs of the model and its stated assumptions, for a device site at Abu Dhabi. They are not measurements."""),
    md("### 5.1 Delivered within deadline, latency and battery: all stacks x all scenarios"),
    code("""
import pandas as pd
SM = R["scenario_matrix"]
scens = list(SM)
def mat(key):
    return pd.DataFrame({sc: {s: SM[sc][s].get(key) for s in SM[sc]} for sc in scens})
print("Uplink delivery within deadline"); display(mat("pdr_deadline").round(3))
print("Confirmed delivery within deadline"); display(mat("pdr_confirmed_deadline").round(3))
print("3GPP stacks without access barring"); display(mat("pdr_deadline_no_barring").dropna(how="all").round(3))
print("Median latency (s)"); display(mat("latency_p50_s").round(1))
print("95th percentile latency (s)"); display(mat("latency_p95_s").round(1))
print("Energy per message (J)"); display(mat("energy_per_msg_j").round(3))
print("Battery life, 5.2 Ah, capped at 15 years"); display(mat("battery_years").round(1))
"""),
    md("### 5.2 Loss causes (fraction of messages, cause of the last failure)"),
    code("""
rows = []
for sc in scens:
    for s, r in SM[sc].items():
        rows.append(dict(scenario=sc, stack=s, **{k: round(v, 4) for k, v in r["causes"].items()}))
pd.DataFrame(rows)
"""),
    md("### 5.3 Link budgets (Monte Carlo, load independent), median LOS, utility wells"),
    code("""
LB = {s: {int(k): v for k, v in d.items()} for s, d in R["link_level"]["link_budget"].items()}
for el in (10, 30, 60, 90):
    names = [r[0] + " [" + r[2] + "]" for r in LB["OP-LB-NBIOT"][el]["rows"]]
    df = pd.DataFrame({s: [r[1] for r in LB[s][el]["rows"]] for s in LB}, index=names)
    print(f"Elevation {el} deg"); display(df.round(2))
"""),
    md("### 5.4 Capacity (devices per km2)\nService capacity: crossing of 90 % on-time delivery, mean of the replications with Student-t 95 % interval; censored replications are reported as bounds. Contention index: crossing of 10 % collision and blocking among the messages that did not fail for another reason (descriptive)."),
    code("""
rows = []
for s, c in R["capacity"]["utility_wells"].items():
    for kind, e in c.items():
        if e:
            rows.append(dict(stack=s, metric=kind, devices_per_km2=e.get("devices_per_km2"), ci95=e.get("devices_per_km2_ci95"),
                             replications=e.get("replications"), censored=e.get("censored"),
                             upper_bound=e.get("upper_bound"), lower_bound=e.get("lower_bound")))
display(pd.DataFrame(rows))
print("Array controls and other scenarios")
display(pd.DataFrame({k: {"devices_per_km2": v.get("devices_per_km2"), "ci95": v.get("devices_per_km2_ci95"),
                          "replications": v.get("replications")} for k, v in R["capacity_array_controls"].items()}).T)
print("Seed-paired ratios"); display(pd.DataFrame(R["capacity_ratios"]).T)
"""),
    md("### 5.5 Goodput versus load (small-satellite curves are projections of the site's delivery)"),
    code("""
rows = [dict(stack=s, **{k: g.get(k) for k in ("devices_per_cell", "pdr", "goodput_bps")}) for s, lst in R["goodput"].items() for g in lst]
pd.DataFrame(rows).pivot_table(index="devices_per_cell", columns="stack", values="pdr").round(3)
"""),
    md("### 5.6 Interference, sensitivities, downlink cases, retransmissions, policy and orbital phase"),
    code("""
I = R["interference"]
print("Delivery vs ISM activity (utility wells)"); display(pd.DataFrame(I["ism_pdr"]).round(3))
print("Operator NB-IoT: dedicated vs co-channel carrier"); display(pd.DataFrame(I["tn_coexistence_pdr"]).round(3))
for s, rows in R["sensitivity"].items():
    print("Sensitivity", s); display(pd.DataFrame(rows)[["case", "pdr_deadline", "energy_per_msg_j"]].round(3))
for s, rows in R["dl_sensitivity"].items():
    print("Downlink case", s); display(pd.DataFrame(rows)[["case", "pdr_deadline", "pdr_confirmed_deadline"]].round(3))
print("LoRaWAN retransmissions"); display(pd.DataFrame(R["lora_retransmission"]).T)
print("Transmit policy"); display(pd.json_normalize(R["policy_matrix"]))
print("Release 2.2 sensitivities (controller, NPDCCH period, release 2.1 timing)")
display(pd.DataFrame({k: {"service": (v["service"] or {}).get("devices_per_km2"), "confirmed": (v["confirmed"] or {}).get("devices_per_km2")}
                      for k, v in R["v22_sensitivity"].items()}).T)
print("Orbital phase (overlapping windows: a sensitivity)"); display(pd.DataFrame({k: v for k, v in R["orbital_phase"].items() if isinstance(v, dict)}).round(3))
"""),
    md("### 5.7 Paper figures"),
    code("""
import glob
from IPython.display import Image, display as _d
for f in sorted(glob.glob("frozen/paper_figs/p_*.png")):
    print(f); _d(Image(f, width=700))
"""),
    code("""
#@title Download results (JSON, CSV, figures)
import shutil
shutil.make_archive("ntnsim_results", "zip", "out")
try:
    from google.colab import files
    files.download("ntnsim_results.zip")
except ImportError:
    print("ntnsim_results.zip written")
"""),
]

nb = dict(cells=cells, metadata=dict(kernelspec=dict(name="python3", display_name="Python 3"),
                                     language_info=dict(name="python"), colab=dict(provenance=[])),
          nbformat=4, nbformat_minor=5)
os.makedirs("dist", exist_ok=True)
with open("NTN_IoT_Operator_vs_LoRaWAN_Simulator_unexecuted.ipynb", "w") as f:
    json.dump(nb, f, indent=1)
print("notebook cells:", len(cells))
