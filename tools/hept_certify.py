"""
Independent check of a claimed 5-chromatic unit-distance graph in the heptagon field, inside |x| < R.

Starts again from the point file only (12 integers per line: x = (1/49) sum c_j xi^j, xi = e^{i pi/21}):
  1. points are distinct, and every point is strictly inside the open disk |x| < R (rigorous interval arithmetic
     on the exact real number |x|^2);
  2. edges = ALL pairs at distance exactly 1: candidate pairs within 1e-6 of distance 1 in floating point are
     decided exactly (|p - q|^2 computed in the field); floating-point error here is far below 1e-6;
  3. NOT 4-colourable: a fresh, non-incremental SAT run per solver (one triangle fixed); each must say UNSAT;
  4. 5-colourable: a 5-colouring found by SAT and checked edge by edge, saved next to the point file.
With --cnf it writes the 4-colouring formula for anyone to re-check.

Usage: python -I tools/hept_certify.py POINTS.txt R [--solvers cadical195 kissat404] [--cnf out.cnf]
"""
import argparse, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
from scipy.spatial import cKDTree
from pysat.solvers import Solver
import cyclo as C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("points"); ap.add_argument("r")
    ap.add_argument("--solvers", nargs="+", default=["cadical195", "kissat404"]); ap.add_argument("--cnf", default=None)
    a = ap.parse_args()
    A = [tuple(int(c) for c in row) for row in np.loadtxt(a.points, dtype=np.int64, ndmin=2)]
    n = len(A)
    distinct = len(set(A)) == n
    R = Fraction(a.r)
    inside = all(C.inside_disk(p, R) for p in A)
    F = C.to_float(np.array(A))
    pairs = cKDTree(F).query_pairs(1 + 1e-6)
    E = []
    for i, j in sorted(pairs):
        if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-6 and C.is_unit(C.sub(A[i], A[j])):
            E.append((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    print(f"points: {n} ({'distinct' if distinct else 'REPEATED'}) | edges (all exact unit distances): {len(E)} | min degree {min(map(len, adj))}")
    print(f"strictly inside the open disk |x| < {R} (exact): {inside}")
    ok = distinct and inside
    best, tri = -1, None
    for i, j in E:
        for k in adj[i] & adj[j]:
            s = len(adj[i]) + len(adj[j]) + len(adj[k])
            if s > best:
                best, tri = s, (i, j, k)
    cnf = [[4 * v + c + 1 for c in range(4)] for v in range(n)] + [[-(4 * i + c + 1), -(4 * j + c + 1)] for i, j in E for c in range(4)]
    cnf += [[4 * v + c + 1] for c, v in enumerate(tri)] if tri else []
    if a.cnf:
        with open(a.cnf, "w") as f:
            f.write(f"p cnf {4 * n} {len(cnf)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cnf))
        print(f"wrote {a.cnf} ({4 * n} variables, {len(cnf)} clauses; triangle {tri} fixed)")
    for s in a.solvers:
        t = time.time()
        with Solver(name=s, bootstrap_with=cnf) as sv:
            sat = sv.solve()
        print(f"4-colourable according to {s}: {sat}   ({time.time() - t:.0f}s)", flush=True)
        ok = ok and sat is False
    cnf5 = [[5 * v + c + 1 for c in range(5)] for v in range(n)] + [[-(5 * i + c + 1), -(5 * j + c + 1)] for i, j in E for c in range(5)]
    with Solver(name="cadical195", bootstrap_with=cnf5) as sv:
        five = sv.solve()
        if five:
            m = {l for l in sv.get_model() if l > 0}
            col = [next(c for c in range(5) if 5 * v + c + 1 in m) for v in range(n)]
            five = all(col[i] != col[j] for i, j in E)
            if five:
                with open(a.points[:-4] + "_colouring5.txt", "w") as f:
                    f.write("\n".join(map(str, col)) + "\n")
    print(f"5-colouring found by SAT and checked proper: {five}")
    ok = ok and bool(five)
    print("RESULT:", f"CERTIFIED 5-chromatic unit-distance graph, {n} points, in the disk |x| < {R}" if ok else "NOT certified")


if __name__ == "__main__":
    main()
