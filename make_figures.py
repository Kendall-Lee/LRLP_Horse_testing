#!/usr/bin/env python3
"""Publication-quality figures for the MSTN SV research note."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
import matplotlib.font_manager as fm

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "svg.fonttype": "none",
})

INK = "#1A1F1D"
INK_SOFT = "#5C665F"
ACCENT = "#0F7C82"      # long-read / detected
WARM = "#B8453A"        # short-read / not detected
NEUTRAL = "#C9CFC9"
LINE = "#8A938C"

# ============================================================
# FIGURE 1: Locus schematic — why short reads can't span it
# ============================================================
fig, ax = plt.subplots(figsize=(7.0, 3.6), dpi=300)
ax.set_xlim(0, 10)
ax.set_ylim(0, 6)
ax.axis("off")

# genomic coordinate axis
axis_y = 5.3
ax.annotate("", xy=(9.3, axis_y), xytext=(0.7, axis_y),
            arrowprops=dict(arrowstyle="-", color=INK_SOFT, lw=1))
for x, label in [(0.7, "67,221,081"), (5.0, "67,221,525"), (9.3, "67,221,681")]:
    ax.plot([x, x], [axis_y - 0.06, axis_y + 0.06], color=INK_SOFT, lw=1)
    ax.text(x, axis_y + 0.18, label, ha="center", va="bottom", fontsize=6.5,
             color=INK_SOFT, family="monospace")
ax.text(5.0, axis_y + 0.55, "MSTN promoter region (chr18 / NC_091701.1)", ha="center",
         va="bottom", fontsize=8, color=INK, weight="medium")

bp_x = 5.0  # breakpoint position on the axis

# --- haplotype tracks ---
hap1_y = 4.55
hap2_y = 3.75
track_left, track_right = 0.7, 9.3

ax.text(0.05, hap1_y, "hap1", fontsize=8, va="center", weight="bold", color=INK)
ax.plot([track_left, track_right], [hap1_y, hap1_y], color=LINE, lw=2.2, solid_capstyle="round")
ax.text(bp_x + 0.55, hap1_y, "no insertion (ancestral)", ha="left", va="center", fontsize=6.8,
         color=INK_SOFT, style="italic")

ax.text(0.05, hap2_y, "hap2", fontsize=8, va="center", weight="bold", color=INK)
ax.plot([track_left, bp_x - 0.15], [hap2_y, hap2_y], color=LINE, lw=2.2, solid_capstyle="round")
ax.plot([bp_x + 0.15, track_right], [hap2_y, hap2_y], color=LINE, lw=2.2, solid_capstyle="round")
ins_box = FancyBboxPatch((bp_x - 0.15, hap2_y - 0.14), 0.30, 0.28,
                          boxstyle="round,pad=0.02,rounding_size=0.03",
                          linewidth=0, facecolor=ACCENT)
ax.add_patch(ins_box)
ax.text(bp_x + 0.55, hap2_y, "227 bp SINE insertion", ha="left", va="center", fontsize=6.8,
         color=ACCENT, weight="bold")

ax.plot([bp_x, bp_x], [hap1_y + 0.05, hap2_y - 0.20], color=INK_SOFT, lw=0.6, ls=(0, (2, 2)))

# --- read length comparison ---
read_y0 = 2.3
ax.text(0.05, read_y0 + 0.55, "Read length vs. variant size", fontsize=8, weight="medium", color=INK)

# scale bar: 1 unit = ~70bp for the local view
def bp_to_x(bp_span, start=bp_x):
    return start

# short read: 150bp, centered so it must terminate at/near breakpoint
sr_len_units = 150 / 227 * 0.30 * 2  # relative to insertion box width already drawn (0.30 units = 227bp)
unit_per_bp = 0.30 / 227
short_len = 150 * unit_per_bp
long_len = 3.2  # drawn much longer, "not to scale", broken ends

# short reads: several, offset vertically, terminating in soft clip at breakpoint
sr_colors = WARM
for i, (start_bp_offset, clipped) in enumerate([(-120, True), (-40, True), (10, True)]):
    y = read_y0 - i * 0.34
    read_start_x = bp_x + start_bp_offset * unit_per_bp
    read_end_x = read_start_x + short_len
    # solid part (aligned)
    clip_x = bp_x
    solid_end = min(read_end_x, clip_x) if read_start_x < clip_x else read_start_x
    ax.plot([read_start_x, min(read_end_x, clip_x)], [y, y], color=sr_colors, lw=3.2,
             solid_capstyle="butt", alpha=0.85)
    if read_end_x > clip_x:
        # clipped portion drawn as hatched/light dashed segment
        ax.plot([clip_x, read_end_x], [y, y], color=sr_colors, lw=3.2,
                 solid_capstyle="butt", alpha=0.28)
    ax.text(read_end_x + 0.08, y, "150bp fragment\n(soft-clipped at breakpoint)" if i == 0 else "",
             fontsize=6.3, va="center", color=INK_SOFT)

# long read: single bar spanning fully across, broken ends (not to scale)
ly = read_y0 - 3 * 0.34 - 0.35
long_start = bp_x - 1.5
long_end = bp_x + 1.5
ax.plot([long_start, long_end], [ly, ly], color=ACCENT, lw=4.2, solid_capstyle="butt", alpha=0.9)
# break marks
for xb in [long_start, long_end]:
    ax.plot([xb - 0.04, xb - 0.01], [ly - 0.09, ly + 0.09], color="white", lw=1.6, zorder=5)
    ax.plot([xb + 0.01, xb + 0.04], [ly - 0.09, ly + 0.09], color="white", lw=1.6, zorder=5)
ax.text(long_end + 0.15, ly, "single HiFi read\n(~15 kb; not to scale)\nspans the full insertion",
         fontsize=6.3, va="center", color=ACCENT, weight="medium")

ax.plot([bp_x, bp_x], [0.55, axis_y], color=INK_SOFT, lw=0.4, ls=(0, (1, 3)), zorder=0)

plt.tight_layout()
plt.savefig("figures/figure1_locus_schematic.png", dpi=300, bbox_inches="tight")
plt.savefig("figures/figure1_locus_schematic.pdf", bbox_inches="tight")
plt.close()
print("Figure 1 done")

# ============================================================
# FIGURE 2: Detection-by-depth results matrix
# ============================================================
fig, ax = plt.subplots(figsize=(6.0, 3.2), dpi=300)

rows = [
    ("Long-read\nSniffles2 (SV-aware)", ["detected", "detected", "detected", "detected"],
     ["het (correct)", "hom (wrong)", "ref (wrong)", "het (correct)"]),
    ("Long-read\nbcftools (SNP/indel)", ["detected", "no call", "no call", "detected"],
     ["het (correct)", "", "", "het (correct)"]),
    ("Short-read\nbcftools (SNP/indel)", ["no call", "no call", "no call", "no call"],
     ["", "", "", ""]),
]
depths = ["1.3x", "2.1x", "5.5x", "10.3x"]

n_rows = len(rows)
n_cols = len(depths)
cell_w, cell_h = 1.6, 1.0
x0, y0 = 2.6, 0.4

for ci, depth in enumerate(depths):
    ax.text(x0 + ci * cell_w + cell_w / 2, y0 + n_rows * cell_h + 0.25, depth,
             ha="center", va="bottom", fontsize=9, weight="bold", color=INK)
ax.text(x0 + n_cols * cell_w / 2, y0 + n_rows * cell_h + 0.75, "Mean depth at MSTN insertion site",
         ha="center", va="bottom", fontsize=8.5, color=INK_SOFT)

for ri, (label, statuses, gts) in enumerate(rows):
    y = y0 + (n_rows - 1 - ri) * cell_h
    ax.text(x0 - 0.15, y + cell_h / 2, label, ha="right", va="center", fontsize=8.2, color=INK)
    for ci, (status, gt) in enumerate(zip(statuses, gts)):
        x = x0 + ci * cell_w
        if status == "detected":
            color = ACCENT if "correct" in gt else "#E3AC51"
            face = color
            alpha = 1.0 if "correct" in gt else 0.75
        else:
            face = NEUTRAL
            alpha = 1.0
        rect = Rectangle((x + 0.06, y + 0.06), cell_w - 0.12, cell_h - 0.12,
                          facecolor=face, alpha=alpha, edgecolor="white", linewidth=2)
        ax.add_patch(rect)
        txtcolor = "white" if status == "detected" else INK_SOFT
        cx, cy = x + cell_w / 2, y + cell_h / 2 + 0.14
        if status == "detected":
            # draw a checkmark as two line segments
            ax.plot([cx - 0.13, cx - 0.03, cx + 0.17], [cy, cy - 0.11, cy + 0.13],
                     color=txtcolor, lw=2.6, solid_capstyle="round", solid_joinstyle="round")
        else:
            ax.plot([cx - 0.13, cx + 0.13], [cy, cy], color=txtcolor, lw=2.6, solid_capstyle="round")
        sub = status if status == "no call" else gt
        ax.text(x + cell_w / 2, y + cell_h / 2 - 0.26, sub, ha="center", va="center",
                 fontsize=6.3, color=txtcolor)

ax.set_xlim(0, x0 + n_cols * cell_w + 0.3)
ax.set_ylim(0, y0 + n_rows * cell_h + 1.1)
ax.axis("off")

# legend
leg_y = 0.05
leg_items = [(ACCENT, "detected, correct genotype"), ("#E3AC51", "detected, wrong genotype"), (NEUTRAL, "not detected")]
lx = x0
for color, label in leg_items:
    ax.add_patch(Rectangle((lx, leg_y), 0.22, 0.16, facecolor=color, edgecolor="none"))
    ax.text(lx + 0.3, leg_y + 0.08, label, fontsize=6.8, va="center", color=INK_SOFT)
    lx += 0.3 + len(label) * 0.052 + 0.35

plt.tight_layout()
plt.savefig("figures/figure2_detection_matrix.png", dpi=300, bbox_inches="tight")
plt.savefig("figures/figure2_detection_matrix.pdf", bbox_inches="tight")
plt.close()
print("Figure 2 done")
