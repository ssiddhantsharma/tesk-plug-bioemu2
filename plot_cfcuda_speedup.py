"""cf-bioemu2 precision paths vs vendor BioEmu2: same L40S, same alignment, same seeds.

Run: uvx --python 3.12 --with matplotlib,numpy python plot_cfcuda_speedup.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DEST = HERE / "figures" / "tesk_cfcuda_speedup.png"
VAR = "T2_WT"

NAVY, PALE, TEAL, RUST, GREY, LGREY, INK = (
    "#0f4d92", "#8fb0d4", "#11685c", "#c1662f", "#7a7a7a", "#cfcece", "#111111")
RATE_PER_S = 1.95 / 3600  # L40S on Modal, $/s

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "axes.labelsize": 12.5, "xtick.labelsize": 11.5, "ytick.labelsize": 13,
    "axes.linewidth": 1.0, "axes.spines.top": False, "axes.spines.right": False,
})

D = {k: json.loads((HERE / f"cfcuda_bench_{k}.json").read_text())
     for k in ("cf", "ref", "exact", "nofp8")}
vendor = {r["variant"]: r for r in json.loads((HERE / "tesk-pilot_results.json").read_text())}


def timing(key):
    return [r for r in D[key]["timing"] if r["variant"] == VAR][0]["sample_seconds"]


def score(key):
    return [s for s in D[key]["scores"] if s["variant"] == VAR][0]


ARMS = [
    ("vendor BioEmu2\nfloat32", NAVY, timing("ref"), vendor[VAR], None),
    ("cf  --exact\nint8 w, float32", PALE, timing("exact"), score("exact"), None),
    ("cf  --no-fp8\nint8 w, f16/bf16", TEAL, timing("nofp8"), score("nofp8"), "nofp8"),
    ("cf  default\n+ FP8", RUST, timing("cf"), score("cf"), "cf"),
]
base = ARMS[0][2]

ex = np.array(score("exact")["plug_rmsd_all"])
flips = {k: int(((np.array(score(k)["plug_rmsd_all"]) < 4) != (ex < 4)).sum())
         for k in ("nofp8", "cf")}

fig = plt.figure(figsize=(14.6, 7.0))
gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.40,
                      left=0.135, right=0.980, top=0.760, bottom=0.215)
pos = np.arange(len(ARMS), dtype=float)

# ------------------------------------------------------------------- A: speed
axA = fig.add_subplot(gs[0, 0])
for i, (_, col, t, _, _) in enumerate(ARMS):
    axA.barh(i, t, 0.62, color=col, edgecolor=INK, linewidth=0.9, zorder=3)
    axA.text(t + 30, i, f"{t:,.0f} s", va="center", fontsize=13.5, fontweight="bold", color=INK)
    axA.text(t + 250, i, f"\\${t * RATE_PER_S:.2f}   {base / t:.2f}x", va="center",
             fontsize=12, color=GREY)
axA.set_yticks(pos)
axA.set_yticklabels([a[0] for a in ARMS])
axA.invert_yaxis()
axA.set_xlim(0, 1680)
axA.set_xticks([0, 250, 500, 750, 1000])
axA.set_xlabel("wall clock for one 200-sample ensemble  (s, sampling only)", labelpad=9)
axA.xaxis.grid(True, color=LGREY, lw=0.9, zorder=0)
axA.set_axisbelow(True)
for sp in ("left", "bottom"):
    axA.spines[sp].set_color(INK)
axA.set_title("Speed", fontsize=15, fontweight="bold", color=INK, pad=13, loc="left")

# -------------------------------------------------------- B: what it measures
axB = fig.add_subplot(gs[0, 1])
for i, (_, col, _, sc, key) in enumerate(ARMS):
    v, (lo, hi) = sc["closed_pct"], sc["closed_pct_ci95"]
    axB.barh(i, v, 0.62, color=col, edgecolor=INK, linewidth=0.9, zorder=3)
    axB.errorbar(v, i, xerr=[[v - lo], [hi - v]], fmt="none", ecolor=INK,
                 elinewidth=1.3, capsize=4, zorder=4)
    axB.text(hi + 2.5, i, f"{v:.1f}%", va="center", fontsize=13.5, fontweight="bold", color=INK)
    if key:
        axB.text(126, i, f"{flips[key]}/200 samples moved", va="center",
                 fontsize=11.5, color=GREY)
axB.set_yticks(pos)
axB.set_yticklabels([])
axB.invert_yaxis()
axB.set_xlim(0, 182)
axB.set_xticks([0, 20, 40, 60, 80, 100])
axB.set_xlabel("TESK2 WT plug closed  (% of samples, plug RMSD < 4 Å)", labelpad=9)
axB.xaxis.grid(True, color=LGREY, lw=0.9, zorder=0)
axB.set_axisbelow(True)
for sp in ("left", "bottom"):
    axB.spines[sp].set_color(INK)
axB.set_title("The quantity the ensemble is for", fontsize=15, fontweight="bold",
              color=INK, pad=13, loc="left")

# ------------------------------------------------------------------- framing
fig.text(0.5, 0.936,
         "Turning FP8 off costs 2% of cf-bioemu2's speed and recovers all of its accuracy",
         ha="center", fontsize=19, fontweight="bold", color=INK)
fig.text(0.5, 0.884,
         "TESK2 WT, 372 aa  ·  same L40S  ·  same cached 9,560-row alignment  ·  same int8 "
         "weights and the same seeds in every cf arm  ·  200 samples, 200 EDM steps, batch 16",
         ha="center", fontsize=11.5, color=GREY)
fig.text(0.5, 0.058,
         "The cf arms are paired, so samples can be compared one to one: f16/bf16 moves none of "
         "the 200 across the 4 Å cut, FP8 moves 76 of them.",
         ha="center", fontsize=12.5, fontweight="bold", color=INK)

DEST.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(DEST, dpi=200, facecolor="white")
plt.close(fig)
print(f"wrote {DEST}   flips={flips}")
