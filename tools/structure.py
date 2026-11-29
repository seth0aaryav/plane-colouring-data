"""
Structure analysis: which building blocks do 5-chromatic graphs contain that 4-colourable ones lack?

For each point file it measures, with exact arithmetic for every edge:
  * size, edges, degree statistics;
  * which unit directions the edges use (u and -u counted together) and how concentrated they are;
  * triangles; rhombi (two triangles sharing an edge, tips at distance sqrt 3);
  * Moser spindles (two rhombi sharing one tip whose other tips are joined by an edge);
  * hexagon wheels (a point whose neighbours include a regular unit hexagon around it);
  * where the points sit: fraction in the inner, middle and outer third of the radius.
Rates are given per point, so graphs of different sizes can be compared.

Usage: python -I tools/structure.py OUT.md LABEL=POINTS.txt[@cx,cy] ...
"""
import math
import os
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import udg


def analyse(label, path, centre=None):
    A = udg.load_points(path)
    F = udg.to_float(A)
    n = len(A)
    E = udg.unit_edges(A)
    adj = udg.adjacency(n, E)
    deg = np.array([len(s) for s in adj])
    # directions: canonical representative of +-u
    dirs = Counter()
    for i, j in E:
        d = tuple((A[j] - A[i]).tolist())
        nd = tuple(-x for x in d)
        dirs[min(d, nd)] += 1
    counts = np.array(sorted(dirs.values(), reverse=True))
    top10 = counts[:10].sum() / max(1, counts.sum())
    p = counts / counts.sum()
    entropy = float(-(p * np.log2(p)).sum())
    # triangles and rhombi
    tri_edges = {}
    ntri = 0
    for i, j in E:
        common = adj[i] & adj[j]
        tri_edges[(i, j)] = common
        ntri += len(common)
    ntri //= 3
    # rhombi: edge (i,j) with two common neighbours a, b -> rhombus with tips a, b
    rhombi_by_tip = {}
    nrh = 0
    for (i, j), common in tri_edges.items():
        cl = sorted(common)
        for x in range(len(cl)):
            for y in range(x + 1, len(cl)):
                a, b = cl[x], cl[y]
                if b in adj[a]:
                    continue
                nrh += 1
                rhombi_by_tip.setdefault(a, set()).add(b)
                rhombi_by_tip.setdefault(b, set()).add(a)
    # spindles: tip a with two far tips b, c (rhombi a-b and a-c) and b-c an edge
    nsp = 0
    for a, far in rhombi_by_tip.items():
        fl = sorted(far)
        for x in range(len(fl)):
            for y in range(x + 1, len(fl)):
                if fl[y] in adj[fl[x]]:
                    nsp += 1
    # hexagon wheels: neighbours of v contain 6 points forming a hexagon (each adjacent to two others)
    nwheel = 0
    for v in range(n):
        nb = adj[v]
        if len(nb) < 6:
            continue
        inner = {w: len(adj[w] & nb) for w in nb}
        if sum(1 for w in nb if inner[w] >= 2) >= 6:
            # check a 6-cycle exists among neighbours with every vertex of inner-degree >= 2
            ok = False
            for start in nb:
                if inner[start] < 2:
                    continue
                for nxt in adj[start] & nb:
                    path, prev, cur = [start], start, nxt
                    for _ in range(5):
                        path.append(cur)
                        cand = [w for w in (adj[cur] & nb) if w != prev and w not in path]
                        if not cand:
                            break
                        prev, cur = cur, cand[0]
                    if len(path) == 6 and start in adj[path[-1]]:
                        ok = True
                        break
                if ok:
                    break
            nwheel += ok
    # radial distribution
    if centre is None:
        cx, cy = F[:, 0].mean(), F[:, 1].mean()
    else:
        cx, cy = centre
    r = np.hypot(F[:, 0] - cx, F[:, 1] - cy)
    R = r.max()
    rings = [float(np.mean(r < R / 3)), float(np.mean((r >= R / 3) & (r < 2 * R / 3))), float(np.mean(r >= 2 * R / 3))]
    return {"label": label, "n": n, "edges": len(E), "avg_deg": float(deg.mean()), "min_deg": int(deg.min()),
            "dirs_used": len(dirs), "top10_share": float(top10), "dir_entropy": entropy,
            "tri_per_pt": ntri / n, "rhombi_per_pt": nrh / n, "spindles_per_pt": nsp / n,
            "wheels_frac": nwheel / n, "rings": rings, "radius": float(R),
            "top_dirs": [(math.degrees(math.atan2(*reversed(udg.to_float(np.array([d]))[0].tolist()))) % 180, c)
                         for d, c in dirs.most_common(8)]}


def main():
    out = sys.argv[1]
    rows = []
    for spec in sys.argv[2:]:
        label, rest = spec.split("=", 1)
        centre = None
        if "@" in rest:
            rest, c = rest.split("@")
            centre = tuple(float(x) for x in c.split(","))
        print("analysing", label, flush=True)
        rows.append(analyse(label, rest, centre))
    L = ["# Structure of 5-chromatic and 4-colourable unit-distance graphs", "",
         "| Graph | Points | Edges | Avg degree | Directions used | Top-10 direction share | Triangles / pt | Rhombi / pt | Spindles / pt | Hexagon wheels | Inner / middle / outer third |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['label']} | {r['n']:,} | {r['edges']:,} | {r['avg_deg']:.2f} | {r['dirs_used']} | {r['top10_share']:.0%} | "
                 f"{r['tri_per_pt']:.2f} | {r['rhombi_per_pt']:.2f} | {r['spindles_per_pt']:.3f} | {r['wheels_frac']:.1%} | "
                 + " / ".join(f"{x:.0%}" for x in r["rings"]) + " |")
    L += ["", "Most used edge directions (angle in degrees, number of edges):", ""]
    for r in rows:
        L.append(f"- {r['label']}: " + ", ".join(f"{a:.1f} ({c})" for a, c in r["top_dirs"]))
    open(out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
