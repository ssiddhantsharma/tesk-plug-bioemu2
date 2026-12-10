"""TESK plug validation figure, cf_time_cost house style.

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

EMU, MDC, INK, GREY, RULE = "#1b5e52", "#8c8c8c", "#111111", "#6b6b6b", "#cfcbc4"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "axes.linewidth": 0.0,
})

LABEL = {
    "T2_A404V": "TESK2  A404V", "T2_WT": "TESK2  WT", "T2_N400A": "TESK2  N400A",
    "T2_R405A": "TESK2  R405A", "T2_F402A": "TESK2  F402A",
    "T2_NFR_AAA": "TESK2  N400A/F402A/R405A", "T1_WT": "TESK1  WT",
    "T1_R384W": "TESK1  R384W",
}
# preprint per-replicate plug_bound_lt4A_pct (results/06_biowulf_md_analysis.json)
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

fig = plt.figure(figsize=(13.6, 0.60 * len(order) + 4.7))
ax = fig.add_axes((0.205, 0.20, 0.50, 0.57))
ys = np.arange(len(order))[::-1]

ax.barh(ys, emu, 0.62, color=EMU, zorder=3)
ax.errorbar(emu, ys, xerr=[emu - lo, hi - emu], fmt="none", ecolor=INK,
            elinewidth=1.2, capsize=2.8, capthick=1.2, zorder=4)

for y, v, _h, var in zip(ys, emu, hi, order, strict=True):
    ax.annotate(f"{v:.1f}%", (108, y), va="center", ha="left", fontsize=11.5,
                fontweight="bold", color=INK, annotation_clip=False)
    reps = MD_REPS.get(var)
    if reps:
        ax.scatter(reps, [y] * len(reps), s=26, color=MDC, zorder=5,
                   edgecolor="white", linewidth=0.7)
        ax.annotate(f"MD {np.mean(reps):.1f}%   ({min(reps):.1f}–{max(reps):.1f})",
                    (126, y), va="center", ha="left", fontsize=9.5, color=GREY,
                    annotation_clip=False)
    else:
        ax.annotate("not simulated in the preprint", (126, y), va="center", ha="left",
                    fontsize=9.5, color=GREY, style="italic", annotation_clip=False)

ax.set_yticks(ys)
ax.set_yticklabels([LABEL[v] for v in order], fontsize=11, color=INK)
ax.tick_params(axis="y", length=0, pad=6)
ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlim(0, 104)
ax.set_xticks([0, 20, 40, 60, 80, 100])
ax.tick_params(axis="x", length=0, labelsize=10, colors=GREY)
ax.set_xlabel("plug closed  (% of samples with plug RMSD < 4 Å)", fontsize=10.5,
              color=GREY, labelpad=9)
ax.xaxis.grid(True, color=RULE, lw=0.7, zorder=0)
ax.set_axisbelow(True)
if t1:
    ax.axhline(len(t1) - 0.5, color=RULE, lw=1.0)

fig.text(0.035, 0.962, "A $10 equilibrium ensemble recovers the plug ordering a 4.5 µs "
         "MD campaign reported", fontsize=19, fontweight="bold", color=INK, va="top")
fig.text(0.035, 0.912,
         f"TESK1/TESK2 C-terminal pseudosubstrate plug  ·  n={n} samples/variant  "
         f"·  seed 20261210  ·  L40S, 3.8 GPU-h  ·  deep ColabFold MSA  "
         f"·  core RMSD to AFDB {core.min():.2f}–{core.max():.2f} Å, all valid",
         fontsize=11, color=GREY, va="top")
fig.add_artist(plt.Line2D([0.035, 0.965], [0.892, 0.892], color=INK, lw=1.6))

fig.legend(handles=[Patch(facecolor=EMU, label="BioEmu2 equilibrium ensemble (this work)"),
                    plt.Line2D([], [], marker="o", ls="none", color=MDC, markersize=7,
                               markeredgecolor="white",
                               label="4.5 µs AMBER MD, one dot per 250 ns replicate "
                                     "(Koppikar preprint)")],
           loc="upper left", bbox_to_anchor=(0.032, 0.878), frameon=False,
           ncol=2, fontsize=11, handletextpad=0.7, columnspacing=2.2)

fig.add_artist(plt.Line2D([0.035, 0.965], [0.122, 0.122], color=RULE, lw=1.0))
fig.text(0.035, 0.092, "Both sides measure the same quantity: core-aligned CA plug RMSD over "
         "residues 399–417, 4 Å cutoff.", fontsize=10.5, fontweight="bold",
         color=INK, va="top")
fig.text(0.035, 0.062,
         "Whisker = 95% bootstrap CI over 200 i.i.d. samples. The MD deletes the 331–396 "
         "linker and simulates the plug as a FREE PEPTIDE, so its value is an escape dwell time "
         "over a finite 250 ns window, not a\npopulation — its three replicates span "
         "9.5–99.8% on F402A, so that 68.8% mean has no precision to compare against. "
         "Ordering agrees on the four variants the preprint simulated (p ≈ 0.04, n=4).",
         fontsize=9.3, color=GREY, va="top", linespacing=1.55)

DEST.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(DEST, dpi=200, facecolor="white")
plt.close(fig)

caption = f"""caption: A $10 BioEmu2 equilibrium ensemble recovers the TESK2 plug mutational ordering reported by a 4.5 us AMBER MD campaign, with tight intervals where the MD's replicates are undetermined.
campaign: tesk_bioemu2_validation
run: tesk-pilot (Modal volume tesk-bioemu2, seed 20261210)
shows: plug closed fraction per variant, BioEmu2 bars with bootstrap CI vs the preprint's per-replicate MD values
hypothesis: an equilibrium emulator recovers the mutational ordering of a long MD campaign at ~1/1000 the cost
key_numbers: {"; ".join(f"{v} {rows[v]['closed_pct']:.1f}%" for v in order)}; cost 3.81 L40S GPU-h / $10.02 billed
gates: deep-MSA arm only; depth-1 arm excluded (core RMSD 18.2 A = invalid fold)
caveats: ordering agreement rests on 4 preprint-simulated variants (p~0.04); MD F402A replicates span 9.5-99.8% so its mean is not a usable comparison; N400A and R405A are new predictions with no MD counterpart; BioEmu2 and the AlphaFold reference pose are both MSA-conditioned so they are not fully independent
source: code/plot_tesk_validation.py; data tesk_bioemu2/tesk-pilot_results.json
"""
DEST.with_suffix(".caption.txt").write_text(caption)
print(f"wrote {DEST}  ({len(order)} variants)")
