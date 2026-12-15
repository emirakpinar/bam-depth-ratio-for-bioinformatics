#!/usr/bin/env python3

import sys, statistics
import pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BIN = 5000    # window size in bp
MINQ = 30     # minimum mapping quality, drops reads that could come from repeats
SKIP = 0.25   # ignore windows where the parent has < 25% of its median depth
TRIM = 6      # ignore 6 windows (30 kb) at each chromosome end for the medians


def count_windows(path):
    """Reads per 5-kb window, divided by the sample's own genome-wide median."""
    bam = pysam.AlignmentFile(path)
    lens = {c: n for c, n in zip(bam.references, bam.lengths) if c != "Mito"}
    counts = {c: [0] * (n // BIN) for c, n in lens.items()}  # full windows only
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.mapping_quality < MINQ or r.reference_name not in counts:
            continue
        i = r.reference_start // BIN
        if i < len(counts[r.reference_name]):
            counts[r.reference_name][i] += 1
    med = statistics.median(v for c in counts for v in counts[c])
    return {c: [v / med for v in vals] for c, vals in counts.items()}


paths = sys.argv[1:]
names = [p.split("/")[-1].replace(".bam", "") for p in paths]
norm = {n: count_windows(p) for n, p in zip(names, paths)}
parent, strains = names[0], names[1:]
chroms = list(norm[parent])


ratio = {}
for s in strains:
    ratio[s] = {}
    for c in chroms:
        ratio[s][c] = [(x / p if p >= SKIP else None)
                       for x, p in zip(norm[s][c], norm[parent][c])]


def chrom_median(vals):
    core = [v for v in vals[TRIM:len(vals) - TRIM] if v is not None]
    return statistics.median(core)


print("chrom " + " ".join(f"{s:>7s}" for s in strains))
for c in chroms:
    meds = [chrom_median(ratio[s][c]) for s in strains]
    flag = "  <- gain or loss" if any(abs(m - 1) > 0.15 for m in meds) else ""
    print(f"{c:5s} " + " ".join(f"{m:7.2f}" for m in meds) + flag)

BLOCK = 10    # windows per block (10 x 5 kb = 50 kb)
with open("depth_ratio_50kb.tsv", "w") as out:
    out.write("chrom\tstart\tend\t" + "\t".join(strains) + "\n")
    for c in chroms:
        n = len(ratio[strains[0]][c])
        for lo in range(0, n, BLOCK):
            hi = min(lo + BLOCK, n)
            kept = [i for i in range(lo, hi) if ratio[strains[0]][c][i] is not None]
            if hi - lo < BLOCK // 2 or len(kept) < 3:
                continue      # too short, or the parent has no usable depth here
            meds = [statistics.median(ratio[s][c][i] for i in kept) for s in strains]
            out.write(f"{c}\t{lo * BIN + 1}\t{hi * BIN}\t" + "\t".join(f"{m:.2f}" for m in meds) + "\n")
print("saved depth_ratio_50kb.tsv")

GAP = 110000
fig, axes = plt.subplots(len(strains), 1, figsize=(9.7, 0.85 * len(strains) + 0.5),
                         dpi=200, sharex=True, squeeze=False)
for ax, s in zip(axes[:, 0], strains):
    offset, ticks = 0, []
    for k, c in enumerate(chroms):
        vals = ratio[s][c]
        m = chrom_median(vals)
        changed = abs(m - 1) > 0.15
        xs = [offset + i * BIN + BIN / 2 for i, v in enumerate(vals) if v is not None]
        ys = [min(max(v, 0.43), 2.42) for v in vals if v is not None]
        colour = "#C0392B" if changed else ("#8c8c8c" if k % 2 == 0 else "#bdbdbd")
        ax.scatter(xs, ys, s=1.5, color=colour, linewidths=0, zorder=3)
        end = offset + len(vals) * BIN
        ax.plot([offset, end], [m, m], color="#222222", lw=1.6 if changed else 0.9, zorder=4)
        if changed:
            ax.text(end + 25000, m, f"{m:.1f}×", va="center", fontsize=12, fontweight="bold")
        ticks.append((offset + end) / 2)
        offset = end + GAP
    for y in (1, 2):
        ax.axhline(y, color="#cfcfcf", lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.set_ylim(0.4, 2.45)
    ax.set_yticks([1, 2])
    ax.set_ylabel(s, rotation=0, ha="right", va="center", fontsize=13)
    ax.tick_params(length=0)
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)
axes[-1, 0].set_xticks(ticks)
axes[-1, 0].set_xticklabels(chroms, fontsize=12)
fig.tight_layout()
fig.savefig("depth_ratio.png", facecolor="white")
print("saved depth_ratio.png")
