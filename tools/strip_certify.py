"""
STRIP VARIANT (strip_certify.py): the region is the open rectangle |x| < L, |y| < W/2 of the strip of width W.
Usage: python -I tools/strip_certify.py POINTS.txt W L [--k 4] [--solvers cadical195 kissat404]

Original description: certify a unit-distance graph with points in the compositum K = Q(zeta84, sqrt5, sqrt11) (96 integers per line,
denominator 4704; tools/compfield.py), independently of the search that produced it:

  1. every pair of points at float distance within 1e-6 of 1 is decided EXACTLY (v * conj(v) == 4704^2), so the
     edge set is the complete unit-distance graph on the points (pairs further than 1e-6 from distance 1 cannot be
     at distance exactly 1: float error here is below 1e-12);
  2. every point is proved strictly inside the open disk with rigorous interval arithmetic;
  3. the k-colouring formula (one triangle fixed) is solved by each requested solver - all must answer UNSAT;
  4. a proper (k+1)-colouring is found and checked edge by edge.

Usage: python -I tools/comp_certify.py POINTS.txt CX CY R [--k 4] [--solvers cadical195 kissat404]
"""
import argparse, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.spatial import cKDTree
from pysat.solvers import Solver
import compfield as KF


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points"); ap.add_argument("w"); ap.add_argument("l")
    ap.add_argument("--k", type=int, default=4); ap.add_argument("--solvers", nargs="+", default=["cadical195", "kissat404"])
    a = ap.parse_args(); t0 = time.time(); K = a.k
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    P = [tuple(int(c) for c in row) for row in np.loadtxt(a.points, dtype=np.int64, ndmin=2)]
    n = len(P); assert len(set(P)) == n, "duplicate points"
    F = KF.to_float(np.array(P, dtype=np.int64))
    E = []
    for i, j in sorted(cKDTree(F).query_pairs(1 + 1e-6)):
        if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6 and KF.is_unit(tuple(x - y for x, y in zip(P[i], P[j]))):
            E.append((i, j))
    log(f"{n} points, {len(E)} edges (all pairs decided exactly)")
    from fractions import Fraction
    ok = all(KF.inside_rect(q, Fraction(a.l), Fraction(a.w) / 2) for q in P)
    log(f"strictly inside the open strip |y| < {a.w}/2 (and |x| < {a.l}): {ok}")
    if not ok:
        log("RESULT: NOT CERTIFIED (a point is not proved inside the strip)"); return
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    tri = max(((i, j, k) for i, j in E for k in adj[i] & adj[j]), key=lambda t: sum(len(adj[v]) for v in t), default=None)
    var = lambda v, c: K * v + c + 1
    cnf = [[var(v, c) for c in range(K)] for v in range(n)] + [[-var(i, c), -var(j, c)] for i, j in E for c in range(K)]
    if tri:
        cnf += [[var(v, c)] for c, v in enumerate(tri)]
    allunsat = True
    for s in a.solvers:
        ts = time.time(); S = Solver(name=s, bootstrap_with=cnf); sat = S.solve(); S.delete()
        log(f"{s}: {'a ' + str(K) + '-colouring EXISTS' if sat else 'no ' + str(K) + '-colouring'} ({time.time() - ts:.0f}s)")
        allunsat &= not sat
    K1 = K + 1; var1 = lambda v, c: K1 * v + c + 1
    cnf1 = [[var1(v, c) for c in range(K1)] for v in range(n)] + [[-var1(i, c), -var1(j, c)] for i, j in E for c in range(K1)]
    S = Solver(name="kissat404", bootstrap_with=cnf1); sat1 = S.solve(); m = set(l for l in (S.get_model() or []) if l > 0); S.delete()
    col = [next((c for c in range(K1) if var1(v, c) in m), -1) for v in range(n)] if sat1 else None
    proper = bool(sat1) and all(col[i] != col[j] for i, j in E) and min(col) >= 0
    log(f"proper {K1}-colouring found and checked: {proper}")
    if allunsat and proper:
        log(f"RESULT: CERTIFIED {K1}-chromatic unit-distance graph, {n} points, in the strip of width {a.w}")
    elif allunsat:
        log(f"RESULT: CERTIFIED not {K}-colourable ({n} points); no {K1}-colouring found")
    else:
        log("RESULT: NOT CERTIFIED")


if __name__ == "__main__":
    main()
