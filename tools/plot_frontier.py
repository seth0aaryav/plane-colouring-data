"""
Draw results/frontier.png: the fewest vertices of a known 5-chromatic unit-distance graph inside a disk of radius r,
before and with the graphs certified in this repository (results/HEADLINE.tsv). A graph inside a disk of radius r also
lies inside every larger disk, so both records are step functions of r. Earlier constructions (as cited in the README
and the paper): Polymath16's 31,171 points in the closed disk of radius 1; J. Parts' 311,509, 75,793 and 11,725
points at radii 1.04, 1.09 and 1.25; C. Shukla's 8,168, 5,713 and 773 points at radii 23/20, 5/4 and 3/2 (open disks).
Usage: python -I tools/plot_frontier.py
"""
import os
from fractions import Fraction

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SURFACE, INK, INK2, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#e1e0d9", "#c3c2b7"
NEW, OLD = "#2a78d6", "#eb6834"          # validated categorical pair (dataviz reference palette, light mode)
XMIN, XMAX = 0.99, 1.56

earlier = [(1.0, 31171, "Polymath16, closed disk"), (1.04, 311509, "Parts"), (1.09, 75793, "Parts"),
           (1.25, 11725, "Parts"), (1.15, 8168, "Shukla"), (1.25, 5713, "Shukla"), (1.5, 773, "Shukla")]
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(ROOT, "results", "HEADLINE.tsv"))][1:]
ours = sorted((float(Fraction(r[0])), int(r[3])) for r in rows if r)


def record(points):
    """step function: breakpoints (r, fewest vertices among graphs with radius <= r)"""
    xs, ys, best = [], [], None
    for x in sorted({p[0] for p in points}):
        m = min(p[1] for p in points if p[0] <= x + 1e-12)
        if best is None or m < best:
            best = m; xs.append(x); ys.append(m)
    return xs + [XMAX], ys + [ys[-1]]


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
fig, ax = plt.subplots(figsize=(8.6, 5.0), dpi=160)
fig.patch.set_facecolor(SURFACE); ax.set_facecolor(SURFACE)
ax.set_yscale("log")
ax.grid(True, which="major", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(AXIS)
ax.tick_params(colors=INK2, labelsize=9)

ox, oy = record([(x, n) for x, n, _ in earlier])
nx, ny = record([(x, n) for x, n, _ in earlier] + ours)
ax.step(ox, oy, where="post", color=OLD, linewidth=2, zorder=2, label="smallest earlier example we know of")
ax.step(nx, ny, where="post", color=NEW, linewidth=2, zorder=3,
        label="with the graphs certified here (CaDiCaL and Kissat)")
ax.scatter([e[0] for e in earlier], [e[1] for e in earlier], s=38, marker="s", color=OLD, edgecolor=SURFACE,
           linewidth=1.2, zorder=4)
ax.scatter([x for x, _ in ours], [n for _, n in ours], s=30, color=NEW, edgecolor=SURFACE, linewidth=1.1, zorder=5)
for x, n, who in earlier:
    ax.annotate(f"{n:,} ({who})", (x, n), xytext=(7, 7), textcoords="offset points", fontsize=8.3, color=INK2)
for x, n in ours:
    if n in (1851, 2172, 3482, 7097):
        ax.annotate(f"{n:,}", (x, n), xytext=(-7, -2), textcoords="offset points", ha="right", va="top",
                    fontsize=8.5, color=INK)
ax.set_xlim(XMIN, XMAX); ax.set_ylim(500, 6e5)
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
ax.set_xlabel("radius r of the disk (open disks, except the Polymath16 graph)", color=INK2)
ax.set_ylabel("vertices (log scale)", color=INK2)
ax.set_title("Fewest vertices of a known 5-chromatic unit-distance graph inside a disk of radius r", loc="left",
             fontsize=11.5, color=INK, pad=12)
leg = ax.legend(loc="upper right", frameon=False, fontsize=9)
for t in leg.get_texts():
    t.set_color(INK)
fig.tight_layout()
out = os.path.join(ROOT, "results", "frontier.png")
fig.savefig(out, facecolor=SURFACE)
print("wrote", out)
