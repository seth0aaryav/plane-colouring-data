"""
Denser unit-distance graphs inside SMALLER disks.

Shukla's graphs use 118 unit vectors (differences of adjacent points). Starting from the points of
G8168 inside a smaller disk, we add candidate points p + u (p in the set, u a unit vector) that lie
inside the disk and have many neighbours, then peel vertices with <= 3 neighbours, and ask a SAT
solver whether the result is 4-colourable.

Edges are found by lookup: q is joined to q + u for each unit vector u. These are genuine unit
distances, possibly not all of them; a graph with fewer edges is easier to colour, so "not
4-colourable" with these edges is still a valid result for the full unit-distance graph.

If it is not 4-colourable, that is a 5-chromatic unit-distance graph in a smaller disk than any of
Shukla's; below radius 1 it would improve the known upper bound r_5 <= 1. Every result must be
re-proved with tools/certify.py (exact edges, exact disk) before it counts.

Usage:
  python -I tools/densify.py OUTDIR --radius 1.10 [--rounds 2] [--min-deg 6] [--max-new 30000]
                             [--minutes 60] [--solver cadical195]
"""

import argparse
import os
import sys
import threading
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver

ANC = os.path.join(ROOT, "data", "shukla_2611.06269", "anc")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--radius", type=float, required=True)
    ap.add_argument("--centre", type=float, nargs=2, default=[0.4376726, -0.3379010])
    ap.add_argument("--rounds", type=int, default=2)
    ap.add_argument("--min-deg", type=int, default=6)
    ap.add_argument("--max-new", type=int, default=30000, help="new points added per round, best first")
    ap.add_argument("--minutes", type=float, default=60)
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--units", default=None, help="file of unit vectors (16 integers per line) to use instead of those of Shukla's graphs")
    ap.add_argument("--seed-graph", default="g8168", choices=["g8168", "g5713", "both"])
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    cx, cy = a.centre
    R = a.radius

    U = set()
    for f in ("g8168.txt", "g5713.txt"):
        A = udg.load_points(os.path.join(ANC, f))
        for i, j in udg.unit_edges(A):
            U.add(tuple((A[j] - A[i]).tolist())); U.add(tuple((A[i] - A[j]).tolist()))
    U = np.array(sorted(U), dtype=np.int64)
    if a.units:
        U = np.loadtxt(a.units, dtype=np.int64, ndmin=2)
    Uf = udg.to_float(U)

    inside = lambda f: (f[:, 0] - cx) ** 2 + (f[:, 1] - cy) ** 2 < (R - 1e-7) ** 2
    names = ["g8168", "g5713"] if a.seed_graph == "both" else [a.seed_graph]
    pts = set()
    for nm in names:
        S = udg.load_points(os.path.join(ANC, nm + ".txt"))
        pts |= {tuple(r) for r in S[inside(udg.to_float(S))].tolist()}
    log(f"{len(U)} unit vectors; radius {R}, centre ({cx}, {cy}): {len(pts)} seed points from {'+'.join(names)}")

    for rd in range(a.rounds):
        P = np.array(sorted(pts), dtype=np.int64)
        Pf = udg.to_float(P)
        count = {}
        for u, uf in zip(U, Uf):
            Q = P + u
            ok = inside(Pf + uf)
            for q in map(tuple, Q[ok].tolist()):
                if q not in pts:
                    count[q] = count.get(q, 0) + 1
        good = sorted((c, q) for q, c in count.items() if c >= a.min_deg)[::-1][: a.max_new]
        pts.update(q for _, q in good)
        log(f"round {rd + 1}: {len(count)} candidates, added {len(good)} with >= {a.min_deg} neighbours; total {len(pts)}")
        if not good:
            break

    # edges by lookup, then peel
    A = np.array(sorted(pts), dtype=np.int64)
    index = {tuple(r): i for i, r in enumerate(A.tolist())}
    E = set()
    for u in U:
        for i, q in enumerate(map(tuple, (A + u).tolist())):
            j = index.get(q)
            if j is not None:
                E.add((min(i, j), max(i, j)))
    n = len(A)
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    alive = set(range(n)); deg = [len(s) for s in adj]
    stack = [v for v in range(n) if deg[v] <= 3]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                deg[w] -= 1
                if deg[w] == 3:
                    stack.append(w)
    keep = sorted(alive)
    remap = {v: k for k, v in enumerate(keep)}
    E = [(remap[i], remap[j]) for i, j in E if i in remap and j in remap]
    A = A[keep]
    n = len(A)
    log(f"after peeling: {n} points, {len(E)} edges")
    if n == 0:
        log(f"RESULT: radius {R}: nothing left after peeling (4-colourable)")
        return
    udg.save_points(os.path.join(a.outdir, "points.txt"), A)

    tri = udg.best_triangle(udg.adjacency(n, E))
    cnf = udg.colouring_cnf(n, E, 4, tri)
    s = Solver(name=a.solver, bootstrap_with=cnf)
    def stop():
        try:
            s.interrupt()
        except NotImplementedError:
            log('this solver cannot be interrupted; the time limit is ignored')
    timer = threading.Timer(a.minutes * 60, stop)
    timer.start()
    t = time.time()
    res = s.solve_limited(expect_interrupt=True)
    timer.cancel()
    verdict = {True: "4-COLOURABLE", False: "NOT 4-colourable (5-chromatic!)", None: "unknown (time limit)"}[res]
    log(f"RESULT: radius {R}: {n} points -> {verdict} ({time.time() - t:.0f}s)")
    if res is False:
        with open(os.path.join(a.outdir, "FOUND.txt"), "w") as f:
            f.write(f"radius {R} centre {cx} {cy}: {n} points, not 4-colourable by {a.solver}\n")


if __name__ == "__main__":
    main()
