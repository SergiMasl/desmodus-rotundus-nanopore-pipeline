#!/usr/bin/env python3
"""Figure for Stage B2: raw reads per Ig constant-region gene, threshold marked,
zero-count and not-annotated genes shown explicitly.
Usage: python make_b2_figure.py run1_exon_counts.tsv b2_ig_expression.png"""
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TH = 10
NOT_ANNOTATED = [("IGKC", "kappa constant"), ("IGHD", "delta heavy")]
NAMES = {"IGHG": "gamma-1 heavy", "IGHM": "mu heavy", "IGHA": "alpha-1 heavy",
         "IGHE": "epsilon heavy", "IGLC6a": "lambda 6-like", "IGLC6b": "lambda 6-like",
         "IGLC1": "lambda 1-like"}

src, out = sys.argv[1:3]
with open(src) as fh:
    rows = [(r["label"], NAMES.get(r["label"], ""), int(r["raw_reads"]), float(r["CPM"]))
            for r in csv.DictReader(fh, delimiter="\t")]
rows.sort(key=lambda r: -r[2])
rows += [(g, d, None, None) for g, d in NOT_ANNOTATED]

blue, gray, ink, ink2 = "#257de0", "#b3b3b3", "#191919", "#666666"
fig, ax = plt.subplots(figsize=(9, 5.4), dpi=160)
n = len(rows)
y = list(range(n))[::-1]
for yi, (g, d, v, cpm) in zip(y, rows):
    det = v is not None and v >= TH
    if v:
        ax.barh(yi, v, height=0.62, color=blue if det else gray, zorder=2)
    txt = ("not annotated in reference" if v is None else
           "0 reads" if v == 0 else f"{v:,}  ({cpm:,.0f} CPM)")
    ax.text((v or 0) + 60, yi, txt, va="center", fontsize=9, color=ink if det else ink2)
ax.set_yticks(y)
ax.set_yticklabels([f"{g}  ({d})" for g, d, _, _ in rows], fontsize=9.5, color=ink)
ax.set_ylim(-0.7, n - 0.3)
ax.axvline(TH, color=ink2, lw=1, ls="--", zorder=3)
ax.text(1500, y[4] + 0.5, f"dashed line: detection threshold = {TH} reads",
        fontsize=8.5, color=ink2, va="center")
ax.set_xlabel("raw reads (primary alignments on each gene's own constant-region exons)",
              fontsize=9.5, color=ink)
ax.set_xlim(0, max(r[2] or 0 for r in rows) * 1.29)
for s in ["top", "right", "left"]:
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(ink2)
ax.tick_params(colors=ink2, labelsize=9)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color="#e6e6e6", lw=0.8, zorder=0)
ndet = sum(1 for r in rows if r[2] is not None and r[2] >= TH)
nloc = sum(1 for r in rows if r[2] is not None)
ax.set_title(f"Immunoglobulin constant-region expression, Diaemus spleen (Run 1)\n"
             f"{ndet} of {nloc} annotated genes detected (blue); below threshold in gray",
             fontsize=11, color=ink, loc="left")
fig.tight_layout()
fig.savefig(out, facecolor="white")
print(f"wrote {out}")
