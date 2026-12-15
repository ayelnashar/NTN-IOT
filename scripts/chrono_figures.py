"""Figures of the chronological simulators (IEEE single column). Usage: PYTHONPATH=. python3 scripts/chrono_figures.py RUNS_DIR"""
import json
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.getcwd())
sys.path.insert(0, os.path.dirname(__file__))
from ntnsim.figures import COL  # noqa: E402
from chrono_capacity import load  # noqa: E402

D = sys.argv[1]
C = json.load(open(os.environ.get("CHRONO_JSON", "frozen/chrono_v2.json")))
OUT = "frozen/paper_figs"
os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
W1 = 3.4
plt.rcParams.update({
    "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.edgecolor": INK, "axes.linewidth": 0.7, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
    "legend.frameon": True, "legend.edgecolor": INK2, "legend.fancybox": False, "legend.framealpha": 1.0,
    "legend.fontsize": 5.8, "lines.linewidth": 1.1, "figure.dpi": 150, "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02})


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=400)
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    plt.close(fig)


def curve(files, flt, key):
    rows = load([os.path.join(D, f) for f in files], flt)
    by = defaultdict(list)
    for r in rows:
        by[r["devices_per_km2"]].append(r[key])
    xs = sorted(by)
    return xs, [sum(by[x]) / len(by[x]) for x in xs], [min(by[x]) for x in xs], [max(by[x]) for x in xs], \
        len(set(r["seed"] for r in rows))


NB, LR = COL["CTRL-NBIOT"], COL["CTRL-LRFHSS"]
fig, axs = plt.subplots(2, 1, figsize=(W1, 4.6))
panels = [
    ("(a) Uplink on-time delivery", [
        (["nb_main.jsonl"], {"barring": "ac"}, "pdr_deadline", NB, "-", "NB-IoT, access barring", "nb_ac"),
        (["nb_main.jsonl"], {"barring": "none"}, "pdr_deadline", NB, "--", "NB-IoT, no barring", "nb_none"),
        (["lr_curve_a.jsonl", "lr_curve_b.jsonl"], None, "pdr_deadline", LR, "-", "LR-FHSS", "lr")]),
    ("(b) Confirmed on-time delivery", [
        (["nb_main.jsonl"], {"barring": "ac"}, "pdr_deadline_confirmed", NB, "-", "NB-IoT, access barring",
         "nb_ac_confirmed"),
        (["lr_conf_a.jsonl"], None, "pdr_deadline_confirmed", LR, ":", "LR-FHSS, $N_\\mathrm{T}=1$", "lr_conf1"),
        (["lr_conf_b.jsonl"], None, "pdr_deadline_confirmed", LR, "--", "LR-FHSS, $N_\\mathrm{T}=3$", "lr_conf3"),
        (["lr_conf_c.jsonl"], None, "pdr_deadline_confirmed", LR, "-", "LR-FHSS, $N_\\mathrm{T}=8$", "lr_conf8")])]
for ax, (title, lines) in zip(axs, panels):
    for files, flt, key, col, ls, lab, ck in lines:
        if not all(os.path.exists(os.path.join(D, f)) for f in files):
            continue
        xs, m, lo, hi, n = curve(files, flt, key)
        ax.fill_between(xs, lo, hi, color=col, alpha=0.18, lw=0)
        ax.plot(xs, m, color=col, ls=ls, label=lab)
        if ck in C and C[ck]["mean"]:
            ax.plot([C[ck]["mean"]], [0.9], marker="o", ms=2.6, color=col, ls="none")
    ax.axhline(0.9, color=INK2, lw=0.6, ls=":")
    ax.set_xlim(0, 20); ax.set_ylim(0.4, 1.0)
    ax.set_ylabel("Delivered within deadline")
    ax.set_title(title, loc="left")
    ax.legend(loc="lower left", ncol=1)
axs[1].set_xlabel("Device density (devices per km², beam cell at 45°)")
fig.tight_layout(h_pad=0.8)
save(fig, "p_chrono_curves")

# one pass at the NB-IoT capacity load, with and without barring
tr_files = [os.path.join(D, "trace_ac.json"), os.path.join(D, "trace_none.json")]
if all(os.path.exists(x) for x in tr_files):
    ta, tn = [json.load(open(x)) for x in tr_files]
    j0, j1 = ta["pass"]
    t = [(j - j0) * 10 for j in range(j0, j1 + 1)]
    fig, axs = plt.subplots(3, 1, figsize=(W1, 4.4), sharex=True)
    for tr, ls, lab in ((ta, "-", "Access barring"), (tn, "--", "No barring")):
        T = tr["trace"]
        w = [T["tr_w"][j] or 1e-30 for j in range(j0, j1 + 1)]
        axs[0].plot(t, [T["tr_ok"][j] / ww if T["tr_w"][j] else float("nan") for j, ww in zip(range(j0, j1 + 1), w)],
                    color=NB, ls=ls, label=lab)
        axs[1].plot(t, [T["tr_dl"][j] / 10 for j in range(j0, j1 + 1)], color=NB, ls=ls, label=lab)
        if tr is ta:
            axs[2].step(t, [T["tr_bar"][j] for j in range(j0, j1 + 1)], where="post", color=NB, lw=0.9)
    ax2 = axs[0].twinx()
    ax2.bar(t, [ta["trace"]["tr_arr"][j] / 10 for j in range(j0, j1 + 1)], width=8, color="#b9b8b2", alpha=0.6, lw=0)
    ax2.set_ylabel("Message starts per second", fontsize=6.2); ax2.grid(False)
    axs[0].set_zorder(ax2.get_zorder() + 1); axs[0].patch.set_visible(False)
    axs[0].set_ylabel("On-time delivery"); axs[0].set_ylim(0, 1.05); axs[0].legend(loc="lower right")
    axs[0].set_title("(a) Delivery of messages starting in each 10 s step", loc="left")
    axs[1].set_ylabel("Downlink busy fraction"); axs[1].set_ylim(0, 1.1)
    axs[1].set_title("(b) Downlink busy time per step", loc="left")
    axs[2].set_ylabel("Barring state"); axs[2].set_ylim(0, 3.05); axs[2].set_yticks([0, 1, 2, 3])
    axs[2].set_title("(c) ab-PerNRSRP steps plus barred access-class fraction", loc="left")
    axs[2].set_xlabel("Time from start of contact (s)")
    fig.tight_layout(h_pad=0.6)
    save(fig, "p_chrono_pass")
print("done")
