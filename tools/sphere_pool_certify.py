"""
Exact certification of a graph found by tools/sphere_pool_cegar.py (points on the sphere of radius 1 with
coordinates in Q(sqrt2), each given by a quaternion q = (a, b, c, d), every entry u + v sqrt2 with integers u, v):
  1. x = (2(bd+ac), 2(cd-ab), a^2-b^2-c^2+d^2) / (a^2+b^2+c^2+d^2) is computed EXACTLY in Q(sqrt2)
     (elements kept as pairs of Fractions (p, q) meaning p + q sqrt2), and |x|^2 = 1 is checked exactly;
  2. points are distinct (exactly); edges are the pairs with x . y = 1/2 exactly (floats only shortlist pairs within
     1e-6, which cannot miss an exact 1/2);
  3. the k-colouring formula (one triangle fixed) is UNSAT for each solver; a (k+1)-colouring is found and checked.
Cone argument: adding the centre gives a unit-distance graph in R^3 that is not (k+1)-colourable.

Usage: python -I tools/sphere_pool_certify.py OUTDIR [--k 4] [--solvers cadical195 kissat404]
"""
import argparse, json, os, time
from fractions import Fraction as Fr
import numpy as np
from pysat.solvers import Solver


def m(x, y): return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def ad(x, y): return (x[0] + y[0], x[1] + y[1])
def sb(x, y): return (x[0] - y[0], x[1] - y[1])
def inv(x):
    n = x[0] * x[0] - 2 * x[1] * x[1]
    assert n != 0
    return (x[0] / n, -x[1] / n)
def fl(x): return float(x[0]) + float(x[1]) * 2 ** 0.5


def point(q):
    a, b, c, d = [(Fr(u), Fr(v)) for u, v in q]
    n2 = ad(ad(m(a, a), m(b, b)), ad(m(c, c), m(d, d)))
    two = (Fr(2), Fr(0)); iv = inv(n2)
    x = m(m(two, ad(m(b, d), m(a, c))), iv)
    y = m(m(two, sb(m(c, d), m(a, b))), iv)
    z = m(sb(sb(ad(m(a, a), m(d, d)), m(b, b)), m(c, c)), iv)
    return (x, y, z)


def dot(p, q): return ad(ad(m(p[0], q[0]), m(p[1], q[1])), m(p[2], q[2]))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--solvers", nargs="+", default=["cadical195", "kissat404"])
    a = ap.parse_args(); t0 = time.time(); K = a.k
    log = lambda s: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {s}", flush=True)
    quats = json.load(open(os.path.join(a.outdir, "quats.json")))
    keep = json.load(open(os.path.join(a.outdir, "keep.json")))
    P = [point(quats[i]) for i in keep]; n = len(P)
    ONE, HALF = (Fr(1), Fr(0)), (Fr(1, 2), Fr(0))
    assert all(dot(p, p) == ONE for p in P), "a point is not exactly on the unit sphere"
    assert len(set(P)) == n, "duplicate points"
    F = np.array([[fl(t) for t in p] for p in P])
    D = F @ F.T
    E = [(i, i + 1 + j) for i in range(n) for j in np.nonzero(np.abs(D[i, i + 1:] - 0.5) < 1e-6)[0].tolist()
         if dot(P[i], P[i + 1 + j]) == HALF]
    log(f"{n} points, all exactly on the unit sphere with coordinates in Q(sqrt2), distinct; {len(E)} edges (x.y = 1/2 exactly)")
    adj = [set() for _ in range(n)]
    for i, j in E: adj[i].add(j); adj[j].add(i)
    tri = max(((i, j, k) for i, j in E for k in adj[i] & adj[j]), key=lambda t: sum(len(adj[v]) for v in t), default=None)
    var = lambda v, c: K * v + c + 1
    cnf = [[var(v, c) for c in range(K)] for v in range(n)] + [[-var(i, c), -var(j, c)] for i, j in E for c in range(K)]
    if tri: cnf += [[var(v, c)] for c, v in enumerate(tri)]
    unsat = True
    for s in a.solvers:
        ts = time.time(); S = Solver(name=s, bootstrap_with=cnf); r = S.solve(); S.delete()
        log(f"{s}: {'a ' + str(K) + '-colouring EXISTS' if r else 'no ' + str(K) + '-colouring'} ({time.time() - ts:.0f}s)")
        unsat &= not r
    K1 = K + 1; v1 = lambda v, c: K1 * v + c + 1
    cnf1 = [[v1(v, c) for c in range(K1)] for v in range(n)] + [[-v1(i, c), -v1(j, c)] for i, j in E for c in range(K1)]
    S = Solver(name="kissat404", bootstrap_with=cnf1); r1 = S.solve(); mm = set(l for l in (S.get_model() or []) if l > 0); S.delete()
    col = [next((c for c in range(K1) if v1(v, c) in mm), -1) for v in range(n)] if r1 else None
    proper = bool(r1) and min(col) >= 0 and all(col[i] != col[j] for i, j in E)
    log(f"proper {K1}-colouring found and checked: {proper}")
    json.dump({"quats": [quats[i] for i in keep], "edges": E}, open(os.path.join(a.outdir, "certified_graph.json"), "w"))
    if unsat:
        log(f"RESULT: CERTIFIED: {n} points on the radius-1 sphere, not {K}-colourable"
            + (f" (chromatic number exactly {K1})" if proper else "")
            + f"; adding the centre gives a unit-distance graph in R^3 that is not {K1}-colourable")
    else:
        log("RESULT: NOT CERTIFIED")


if __name__ == "__main__":
    main()
