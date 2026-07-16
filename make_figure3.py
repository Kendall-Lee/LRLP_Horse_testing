#!/usr/bin/env python3
"""Figure 3: theoretical vs empirical P(both alleles sampled) vs depth."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.8,
})

INK = "#1A1F1D"
INK_SOFT = "#5C665F"
ACCENT = "#0F7C82"
WARM = "#B8453A"
NEUTRAL = "#C9CFC9"

with open("data/curve_data.json") as f:
    d = json.load(f)

fig, ax = plt.subplots(figsize=(5.2, 3.6), dpi=300)

ax.plot(d["depth_range"], d["theoretical_curve"], color=ACCENT, lw=2.0,
        label="Theoretical (Poisson model)")
ax.scatter(d["tested_depths"], d["empirical_pts"], color=WARM, s=42, zorder=5,
           label="Empirical (resampled from real reads, n=5,000 draws)", edgecolor="white", linewidth=0.8)

# mark our 4 actual single-draw outcomes
actual_outcomes = [
    (1.33, True), (2.09, False), (5.48, True), (10.30, True)
]  # True = both alleles were actually sampled in our real downsample
for x, saw_both in actual_outcomes:
    y = -9
    marker = "o" if saw_both else "x"
    color = ACCENT if saw_both else INK_SOFT
    ax.scatter([x], [y], marker=marker, color=color, s=28, clip_on=False, zorder=6)

ax.set_xlim(0, 15)
ax.set_ylim(-18, 105)
ax.set_xlabel("Mean depth at locus", color=INK)
ax.set_ylabel("P(reads from both haplotypes sampled)", color=INK)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_color(INK_SOFT)
ax.spines["bottom"].set_color(INK_SOFT)
ax.tick_params(colors=INK_SOFT)
ax.yaxis.set_major_formatter(lambda x, _: f"{int(x)}%" if x >= 0 else "")
ax.axhline(0, color=INK_SOFT, lw=0.6, ls=(0, (2, 2)))

ax.text(15.3, -9, "our actual\nsingle draws", fontsize=6.5, color=INK_SOFT, va="center", ha="left")

legend = ax.legend(loc="upper left", bbox_to_anchor=(0.02, 0.98), fontsize=7, frameon=False)
plt.tight_layout()
plt.savefig("figures/figure3_sampling_validation.png", dpi=300, bbox_inches="tight")
plt.savefig("figures/figure3_sampling_validation.pdf", bbox_inches="tight")
print("Figure 3 done")
