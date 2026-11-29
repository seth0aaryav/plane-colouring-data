"""
Spindle test with Kissat (fast on graphs inside radius 1), eliminating candidates with each colouring found.

For a pivot c and points q at an exact rational squared distance d^2 from c (spindle-rotatable distances),
q is "forced" if every 4-colouring gives q the colour of c. Each colouring found rules out every q that
got a different colour; the survivors are tested one at a time by forbidding q and c from sharing a colour.
Usage: python -I tools/spindle_test_k.py SOURCE_POINTS.txt --pivot-near X Y --radius 0.99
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
    sq = udg.exact_sq_dist(B - B[c]); rat = np.all(sq[:, 1:] == 0, axis=1)
    cands = {int(i): Fraction(int(sq[i, 0]), udg.DEN ** 2) for i in np.nonzero(rat)[0] if i != c}
    cands = {i: d for i, d in cands.items() if Fraction(1, 4) < d < Fraction(a.radius) ** 2}
    log(f"pivot ({FB[c,0]:.5f}, {FB[c,1]:.5f}); {n} points within {a.radius}; {len(E)} edges; {len(cands)} candidates")
    var = lambda v, col: K * v + col + 1
    base = [[var(v, col) for col in range(K)] for v in range(n)] + \
           [[-var(i, col), -var(j, col)] for i, j in E for col in range(K)]

    def colouring(extra):
        s = Solver(name="kissat404", bootstrap_with=base + extra)
        ok = s.solve(); m = s.get_model() if ok else None; s.delete()
        if not ok:
            return None
        col = [0] * n
        for lit in m:
            if 0 < lit <= K * n:
                v, cc = divmod(lit - 1, K); col[v] = cc
        return col

    col = colouring([])
    if col is None:
        log("RESULT: the graph inside the disk is already not 4-colourable"); return
    alive = {q for q in cands if col[q] == col[c]}
    log(f"first colouring rules out {len(cands) - len(alive)} candidates; {len(alive)} left")
    forced = []
    while alive:
        q = min(alive, key=lambda i: cands[i])
        t = time.time()
        col = colouring([[-var(q, cc), -var(c, cc)] for cc in range(K)])
        if col is None:
            forced.append((str(cands[q]), q)); alive.discard(q)
            log(f"d^2 = {cands[q]}: point {q} FORCED SAME COLOUR as the pivot ({time.time() - t:.0f}s)")
        else:
            before = len(alive)
            alive = {x for x in alive if col[x] == col[c]}
            log(f"d^2 = {cands[q]}: point {q} can differ ({time.time() - t:.0f}s); colouring rules out {before - len(alive)}; {len(alive)} left")
    log(f"RESULT: {len(forced)} forced pairs: {forced}")

if __name__ == "__main__":
    main()
