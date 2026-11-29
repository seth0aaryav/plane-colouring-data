"""
Shrink the DISK, one outermost point at a time.

Start from a 5-chromatic point set (indices into g8168). Repeatedly:
  * find the smallest circle enclosing the current set and the points on it (2 or 3 points);
  * try removing one of them (then peel vertices of degree <= 3); keep the removal only if the
    solver proves the rest is still not 4-colourable, and then keep only the solver's core;
  * a point whose removal makes the graph 4-colourable is marked essential.
It stops when every point on the enclosing circle is essential.

Every saved step is a (radius, points) pair proved by the search's solver only; tools/certify.py
re-proves a chosen step from its own point file inside an exact rational disk.

Usage:
  python -I tools/radius_shrink.py START_INDICES.txt OUTDIR [--seed 0]
"""

import argparse
import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver

K = 4


def mec(P):
    """Smallest enclosing circle (Welzl, iterative); returns (cx, cy, r)."""
    def c2(a, b):
        return ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, math.dist(a, b) / 2)

    def c3(a, b, c):
        ax, ay = a; bx, by = b; cx, cy = c
        d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
        if abs(d) < 1e-18:
            return None
        ux = ((ax*ax+ay*ay)*(by-cy) + (bx*bx+by*by)*(cy-ay) + (cx*cx+cy*cy)*(ay-by)) / d
        uy = ((ax*ax+ay*ay)*(cx-bx) + (bx*bx+by*by)*(ax-cx) + (cx*cx+cy*cy)*(bx-ax)) / d
        return (ux, uy, math.dist((ux, uy), a))

    inside = lambda c, p: math.dist((c[0], c[1]), p) <= c[2] + 1e-12
    Q = P[:]
    random.Random(1).shuffle(Q)
    c = None
    for i, p in enumerate(Q):
        if c is None or not inside(c, p):
            c = (p[0], p[1], 0.0)
            for j in range(i):
                if not inside(c, Q[j]):
                    c = c2(p, Q[j])
                    for k in range(j):
                        if not inside(c, Q[k]):
                            c = c3(p, Q[j], Q[k]) or c
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("start")
    ap.add_argument("outdir")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--base", default=None, help="point file (16 integers per line) that START indexes into; default Shukla's g8168. "
                    "With --base, START may be the word 'all'")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)

    A = udg.load_points(args.base or os.path.join(ROOT, "data", "shukla_2611.06269", "anc", "g8168.txt"))
    F = udg.to_float(A)
    n = len(A)
    E = udg.unit_edges(A)
    adj = udg.adjacency(n, E)
    active = set(range(n)) if args.start == "all" else {int(x) for x in open(args.start).read().split()}
    tri = udg.best_triangle(adj, sorted(active))
    tri_set = set(tri)

    def peel(s):
        s = set(s) | tri_set
        deg = {v: len(adj[v] & s) for v in s}
        stack = [v for v in s if deg[v] <= K - 1 and v not in tri_set]
        while stack:
            v = stack.pop()
            if v not in s:
                continue
            s.discard(v)
            for u in adj[v] & s:
                deg[u] -= 1
                if deg[u] <= K - 1 and u not in tri_set:
                    stack.append(u)
        return s

    var = lambda v, c: v * K + c + 1
    sel = lambda v: n * K + v + 1
    solver = Solver(name="cadical195")
    for v in range(n):
        if v in tri_set:
            solver.add_clause([var(v, tri.index(v))])
        else:
            solver.add_clause([-sel(v)] + [var(v, c) for c in range(K)])
    for i, j in E:
        for c in range(K):
            solver.add_clause([-var(i, c), -var(j, c)])

    def unsat_core(s):
        assum = [sel(v) for v in s if v not in tri_set]
        rng.shuffle(assum)
        if solver.solve(assumptions=assum):
            return None
        return {lit - n * K - 1 for lit in (solver.get_core() or [])} | tri_set

    def circle(s):
        return mec([tuple(F[v]) for v in s])

    active = peel(active)
    essential = set()
    step = 0

    def save(note):
        cx, cy, r = circle(active)
        rec = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "step": step, "points": len(active),
               "radius": round(r, 6), "centre": [round(cx, 6), round(cy, 6)], "note": note}
        with open(os.path.join(args.outdir, f"step{step:03d}_{len(active)}pts_r{r:.5f}.txt"), "w") as f:
            f.write("\n".join(map(str, sorted(active))) + "\n")
        # the exact coordinates as well, so every step can be re-proved on its own (tools/certify.py)
        udg.save_points(os.path.join(args.outdir, f"step{step:03d}_{len(active)}pts_r{r:.5f}_points.txt"), A[sorted(active)])
        with open(os.path.join(args.outdir, "progress.jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\n")
        log(f"SAVED step {step}: {len(active)} points, radius {r:.5f} ({note})")

    save("start")
    while True:
        cx, cy, r = circle(active)
        far = sorted(active - tri_set - essential, key=lambda v: -math.dist((cx, cy), F[v]))
        support = [v for v in far if math.dist((cx, cy), F[v]) > r - 1e-9]
        if not support:
            log(f"FINISHED: every point on the enclosing circle (radius {r:.5f}) is essential "
                f"or in the fixed triangle; {len(active)} points")
            break
        v = support[0]
        t = time.time()
        core = unsat_core(peel(active - {v}))
        if core is None:
            essential.add(v)
            log(f"point {v} (distance {math.dist((cx, cy), F[v]):.5f}) is essential ({time.time() - t:.0f}s)")
            continue
        step += 1
        active = peel(core)
        save(f"removed outer point {v}; {time.time() - t:.0f}s")


if __name__ == "__main__":
    main()
