"""
Decisive test for spindling below radius 1 (no new arithmetic needed).

A spindle rotation about a pivot c by the angle with cos = 1 - 1/(2 d^2) sends every point q at distance d
from c to a point exactly 1 away from q. If a graph G inside the disk of radius r about c forces q to have
the SAME colour as c in every 4-colouring, then G together with its rotated copy (also inside the disk)
cannot be 4-coloured: q and its image are 1 apart but both must share c's colour.

So: take the points of a proved graph inside radius r of c, and for every q at an exact rational squared
distance d^2 in [1/4, r^2) from c, ask whether "colour(q) != colour(c)" is possible.
Usage: python -I tools/spindle_test.py SOURCE_POINTS.txt --pivot-near X Y --radius 0.99
"""
import argparse, math, os, sys, time
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import udg
from pysat.solvers import Solver
K = 4

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source"); ap.add_argument("--pivot-near", type=float, nargs=2, required=True)
    ap.add_argument("--radius", type=float, default=0.99)
    a = ap.parse_args(); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:5.1f}m] {m}", flush=True)
    A = udg.load_points(a.source); F = udg.to_float(A)
    c = int(np.argmin(np.hypot(F[:, 0] - a.pivot_near[0], F[:, 1] - a.pivot_near[1])))
    keep = np.nonzero(np.hypot(F[:, 0] - F[c, 0], F[:, 1] - F[c, 1]) < a.radius - 1e-7)[0]
    B = A[keep]; FB = F[keep]; c = int(np.nonzero(keep == c)[0][0])
    E = udg.unit_edges(B); n = len(B)
    log(f"pivot at ({FB[c,0]:.5f}, {FB[c,1]:.5f}); {n} points within {a.radius}; {len(E)} edges")
    sq = udg.exact_sq_dist(B - B[c])
    rat = np.all(sq[:, 1:] == 0, axis=1)
    cands = [(Fraction(int(sq[i, 0]), udg.DEN ** 2), i) for i in np.nonzero(rat)[0] if i != c]
    cands = sorted((d2, i) for d2, i in cands if Fraction(1, 4) < d2 < Fraction(a.radius) ** 2)
    log(f"{len(cands)} candidate points at exact rational squared distance: {sorted({str(d) for d, _ in cands})}")
    var = lambda v, col: K * v + col + 1
    s = Solver(name="cadical195")
    for v in range(n): s.add_clause([var(v, col) for col in range(K)])
    for i, j in E:
        for col in range(K): s.add_clause([-var(i, col), -var(j, col)])
    if not s.solve(assumptions=[var(c, 0)]):
        log("RESULT: the graph inside the disk is already not 4-colourable"); return
    forced = []
    for d2, q in cands:
        t = time.time()
        possible = s.solve(assumptions=[var(c, 0), -var(int(q), 0)])
        log(f"d^2 = {d2} (d = {math.sqrt(d2):.4f}), point {q}: {'can differ' if possible else 'FORCED SAME COLOUR as the pivot'} ({time.time() - t:.0f}s)")
        if not possible: forced.append((d2, int(q)))
    log(f"RESULT: {len(forced)} forced pairs: {forced}")

if __name__ == "__main__":
    main()
