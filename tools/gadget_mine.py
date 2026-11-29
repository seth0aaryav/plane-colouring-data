"""
Mine forcing gadgets: small point sets in which every 4-colouring gives two points at a NON-unit
distance different colours (a "virtual edge"), or the same colour (an "equality").

A gadget only depends on the differences between its points, so a forced relation found once holds
for every translated copy - the reusable lemma behind spindle-style proofs.

Method: take the points of a known graph within radius RHO of a random centre, peel vertices with
<= 3 neighbours (this never changes which relations are forced among the rest), sample many random
4-colourings to rule out most pairs cheaply, then prove the survivors with the solver:
  forced different  <=>  for every colour c, "p and q both get colour c" is impossible (4 solves);
  forced equal      <=>  "p and q get different colours" is impossible (1 solve).

Output (JSON lines): vector q - p (16 integers), kind, length, gadget points relative to p.

Usage: python -I tools/gadget_mine.py SOURCE_POINTS.txt OUT.jsonl [--rho 0.5] [--trials 200]
                                      [--samples 30] [--seed 1]
"""

import argparse
import json
import math
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver

K = 4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source")
    ap.add_argument("out")
    ap.add_argument("--rho", type=float, default=0.5)
    ap.add_argument("--trials", type=int, default=200)
    ap.add_argument("--samples", type=int, default=30)
    ap.add_argument("--max-pairs", type=int, default=400)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)

    A = udg.load_points(a.source)
    F = udg.to_float(A)
    E = udg.unit_edges(A)
    adj = udg.adjacency(len(A), E)
    log(f"{len(A)} points, {len(E)} edges from {os.path.basename(a.source)}; rho {a.rho}")
    found = {}
    tested = 0
    for trial in range(a.trials):
        c = rng.randrange(len(A))
        d = np.hypot(F[:, 0] - F[c, 0], F[:, 1] - F[c, 1])
        H = set(np.nonzero(d < a.rho)[0].tolist())
        deg = {v: len(adj[v] & H) for v in H}
        stack = [v for v in H if deg[v] <= 3]
        while stack:
            v = stack.pop()
            if v not in H:
                continue
            H.discard(v)
            for w in adj[v] & H:
                deg[w] -= 1
                if deg[w] == 3:
                    stack.append(w)
        if len(H) < 10:
            continue
        Hl = sorted(H)
        loc = {v: i for i, v in enumerate(Hl)}
        n = len(Hl)
        var = lambda i, col: K * i + col + 1
        s = Solver(name="cadical195")
        for i in range(n):
            s.add_clause([var(i, col) for col in range(K)])
        for v in Hl:
            for w in adj[v] & H:
                if v < w:
                    for col in range(K):
                        s.add_clause([-var(loc[v], col), -var(loc[w], col)])
        cols = []
        for k in range(a.samples):
            if k:
                s.set_phases([(x if rng.random() < 0.5 else -x) for x in range(1, K * n + 1)])
            if not s.solve():
                log(f"trial {trial}: the {n}-point neighbourhood itself is not 4-colourable")
                cols = None
                break
            m = s.get_model()
            col = [0] * n
            for lit in m:
                if 0 < lit <= K * n:
                    i, cc = divmod(lit - 1, K)
                    col[i] = cc
            cols.append(col)
        if not cols:
            s.delete()
            continue
        cand = []
        for i in range(n):
            for j in range(i + 1, n):
                p, q = Hl[i], Hl[j]
                if q in adj[p]:
                    continue
                dist = math.hypot(F[q, 0] - F[p, 0], F[q, 1] - F[p, 1])
                if dist < 0.05:
                    continue
                same = [cl[i] == cl[j] for cl in cols]
                if not any(same):
                    cand.append((i, j, "different"))
                elif all(same):
                    cand.append((i, j, "equal"))
        rng.shuffle(cand)
        for i, j, kind in cand[: a.max_pairs]:
            tested += 1
            if kind == "different":
                forced = all(not s.solve(assumptions=[var(i, col), var(j, col)]) for col in range(K))
            else:
                # "p and q get different colours": for some pair of colours (c1 != c2) p has c1 and q has c2
                forced = all(not s.solve(assumptions=[var(i, c1), var(j, c2)])
                             for c1 in range(K) for c2 in range(K) if c1 != c2)
            if forced:
                p, q = Hl[i], Hl[j]
                vec = tuple((A[q] - A[p]).tolist())
                key = (vec, kind)
                if key not in found or len(found[key]["gadget"]) > n:
                    rel = (A[Hl] - A[p]).tolist()
                    rad = float(max(math.hypot(*(F[v] - (F[p] + F[q]) / 2)) for v in Hl))
                    found[key] = {"vector": list(vec), "kind": kind,
                                  "length": math.hypot(F[q, 0] - F[p, 0], F[q, 1] - F[p, 1]),
                                  "gadget_points": len(Hl), "gadget_radius_from_midpoint": rad, "gadget": rel}
        s.delete()
        if trial % 10 == 0:
            kinds = {}
            for (v, k) in found:
                kinds[k] = kinds.get(k, 0) + 1
            log(f"trial {trial}: neighbourhood {n} points; {tested} pairs proved/tested so far; distinct forced relations {kinds}")
    with open(a.out, "w") as f:
        for rec in sorted(found.values(), key=lambda r: (r["kind"], r["gadget_points"])):
            f.write(json.dumps(rec) + "\n")
    kinds = {}
    for rec in found.values():
        kinds[rec["kind"]] = kinds.get(rec["kind"], 0) + 1
    log(f"DONE: {len(found)} distinct forced relations {kinds}; smallest gadgets: " +
        ", ".join(f"{r['kind']} len {r['length']:.3f} ({r['gadget_points']} pts, radius {r['gadget_radius_from_midpoint']:.2f})"
                  for r in sorted(found.values(), key=lambda r: r['gadget_points'])[:8]))


if __name__ == "__main__":
    main()
