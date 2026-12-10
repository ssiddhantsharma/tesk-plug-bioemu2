"""Plug closed fraction per variant, BioEmu2 vs the preprint's MD.

Run: uvx --python 3.12 --with matplotlib,numpy python plot_tesk_validation.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
DEST = HERE / "figures" / "tesk_plug_bioemu2_validation.png"

NAVY, GREY, LGREY, INK = "#0f4d92", "#7a7a7a", "#cfcece", "#111111"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12.5,
    "axes.linewidth": 1.0, "axes.spines.top": False, "axes.spines.right": False,
})

LABEL = {
    "T2_A404V": "TESK2  A404V", "T2_WT": "TESK2  WT", "T2_N400A": "TESK2  N400A",
    "T2_R405A": "TESK2  R405A", "T2_F402A": "TESK2  F402A",
    "T2_NFR_AAA": "TESK2  N400A/F402A/R405A", "T1_WT": "TESK1  WT",
    "T1_R384W": "TESK1  R384W",
}
# preprint per-replicate plug_bound_lt4A_pct, results/06_biowulf_md_analysis.json
MD_REPS = {
    "T2_WT": [98.4, 97.3, 83.1], "T2_NFR_AAA": [1.9, 18.8, 13.8],
    "T2_F402A": [99.8, 9.5, 97.1], "T2_A404V": [99.5, 99.2, 100.0],
    "T1_WT": [0.8, 1.7, 0.0], "T1_R384W": [15.4, 10.8, 25.8],
}

rows = {r["variant"]: r for r in json.loads((HERE / "tesk-pilot_results.json").read_text())}
t2 = sorted([v for v in rows if v.startswith("T2_")], key=lambda v: -rows[v]["closed_pct"])
t1 = sorted([v for v in rows if v.startswith("T1_")], key=lambda v: -rows[v]["closed_pct"])
order = t2 + t1

emu = np.array([rows[v]["closed_pct"] for v in order])
lo = np.array([rows[v]["closed_pct_ci95"][0] for v in order])
hi = np.array([rows[v]["closed_pct_ci95"][1] for v in order])
core = np.array([rows[v]["core_rmsd_to_afdb_mean"] for v in order])
n = rows[order[0]]["n_samples"]

fig, ax = plt.subplots(figsize=(13.4, 7.6))
pos = np.arange(len(order))

ax.barh(pos, emu, 0.64, color=NAVY, edgecolor=INK, linewidth=0.9, zorder=3)
ax.errorbar(emu, pos, xerr=[emu - lo, hi - emu], fmt="none", ecolor=INK,
            elinewidth=1.3, capsize=4, zorder=4)

for i, var in enumerate(order):
    ax.text(107, i, f"{emu[i]:.1f}%", va="center", fontsize=13.5, fontweight="bold",
            color=INK)
    reps = MD_REPS.get(var)
    if reps:
        ax.scatter(reps, [i] * len(reps), s=42, color=GREY, zorder=5,
                   edgecolor="white", linewidth=0.8)
        ax.text(124, i, f"MD {np.mean(reps):.1f}%   ({min(reps):.1f} to {max(reps):.1f})",
                va="center", fontsize=11.5, color=GREY)
    else:
        ax.text(124, i, "not simulated in the preprint", va="center", fontsize=11.5,
                color=GREY, style="italic")

ax.set_yticks(pos)
ax.set_yticklabels([LABEL[v] for v in order])
ax.invert_yaxis()
ax.set_xlim(0, 104)
ax.set_xticks([0, 20, 40, 60, 80, 100])
ax.set_xlabel("plug closed  (% of samples with plug RMSD < 4 Å)", labelpad=10)
ax.xaxis.grid(True, color=LGREY, lw=0.9, zorder=0)
ax.set_axisbelow(True)
ax.spines["left"].set_color(INK)
ax.spines["bottom"].set_color(INK)
ax.axhline(len(t2) - 0.5, color=LGREY, lw=1.2)

ax.set_title("TESK plug autoinhibition · BioEmu2 equilibrium ensemble vs a 4.5 µs "
             "AMBER campaign", fontsize=17, fontweight="bold", pad=34, color=INK)

fig.legend(handles=[Patch(facecolor=NAVY, edgecolor=INK, lw=0.9,
                          label="BioEmu2 equilibrium ensemble (this work)"),
                    plt.Line2D([], [], marker="o", ls="none", color=GREY, markersize=8,
                               markeredgecolor="white",
                               label="AMBER MD, one dot per 250 ns replicate "
                                     "(Koppikar preprint)")],
           loc="upper center", bbox_to_anchor=(0.5, 0.915), ncol=2, frameon=False,
           fontsize=12.5, columnspacing=2.4)

fig.text(0.5, 0.192,
         f"n={n} samples/variant · seed 20261210 · L40S, 3.8 GPU-h, $10.02 · "
         f"deep ColabFold MSA · core RMSD to AlphaFold {core.min():.2f} to "
         f"{core.max():.2f} Å, every cell valid",
         ha="center", fontsize=11.5, color=INK)
fig.text(0.5, 0.012,
         "Both sides measure core-aligned CA plug RMSD over residues 399 to 417, 4 Å cutoff. "
         "Each sample is an independent draw, so unlike MD frames they carry no\n"
         "autocorrelation, but the whisker is 95% bootstrap sampling error on BioEmu2's own "
         "distribution and does not bound its distance from true equilibrium.\n"
         "The MD deletes the 331 to 396 linker and runs the plug as a free peptide, so its "
         "value is an escape dwell time over 250 ns, not a population: its three\n"
         "F402A replicates span 9.5 to 99.8%, so that 68.8% mean has no precision to compare "
         "against. Ordering agrees on the four variants the preprint ran (p ≈ 0.04, n=4).",
         ha="center", va="bottom", fontsize=10.5, color=GREY, style="italic",
         linespacing=1.6)

fig.subplots_adjust(left=0.195, right=0.685, top=0.855, bottom=0.335)
DEST.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(DEST, dpi=200, facecolor="white")
plt.close(fig)
print(f"wrote {DEST}  ({len(order)} variants)")
