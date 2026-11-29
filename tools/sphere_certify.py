"""
Certify a graph on the sphere of radius 1 found by tools/sphere_cegar.py, in exact arithmetic:
  1. replay the construction (words.json) exactly in Q(sqrt2, sqrt3, sqrt5, sqrt11) and keep the points keep.json;
  2. check every point is exactly a unit vector, and the points are distinct;
  3. edges: every pair whose float dot product is within 1e-6 of 1/2 is decided exactly (x . y == 1/2); pairs
     further away cannot have dot product exactly 1/2;
  4. the k-colouring formula (one triangle fixed) must be UNSAT for each solver; a (k+1)-colouring is found and
     checked edge by edge.
Then the set is a finite unit-distance graph on the radius-1 sphere with chromatic number k+1, and adding the
centre gives a unit-distance graph in R^3 with chromatic number k+2 (cone argument).

Usage: python -I tools/sphere_certify.py OUTDIR [--k 4] [--solvers cadical195 kissat404]
"""
import argparse, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from pysat.solvers import Solver
import sphere as S


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir"); ap.add_argument("--k", type=int, default=4)
    ap.add_argument("--solvers", nargs="+", default=["cadical195", "kissat404"])
    a = ap.parse_args(); t0 = time.time(); K = a.k
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    words = [tuple(w) for w in json.load(open(os.path.join(a.outdir, "words.json")))]
    keep = json.load(open(os.path.join(a.outdir, "keep.json")))
    allp = S.exact_points(words)
    P = [allp[i] for i in keep]; n = len(P)
    assert all(S.is_unit_exact(p) for p in P), "a point is not exactly on the unit sphere"
    assert len(set(P)) == n, "duplicate points"
    F = np.array([[S.fval(t) for t in p] for p in P])
    D = F @ F.T
    E = []
    for i in range(n):
        for j in np.nonzero(np.abs(D[i, i + 1:] - 0.5) < 1e-6)[0].tolist():
            if S.adjacent_exact(P[i], P[i + 1 + j]):
                E.append((i, i + 1 + j))
    log(f"{n} points, all exactly on the unit sphere and distinct; {len(E)} edges (x . y = 1/2 exactly)")
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    tri = max(((i, j, k) for i, j in E for k in adj[i] & adj[j]), key=lambda t: sum(len(adj[v]) for v in t), default=None)
    var = lambda v, c: K * v + c + 1
    cnf = [[var(v, c) for c in range(K)] for v in range(n)] + [[-var(i, c), -var(j, c)] for i, j in E for c in range(K)]
    if tri:
        cnf += [[var(v, c)] for c, v in enumerate(tri)]
    unsat = True
    for s in a.solvers:
        ts = time.time(); Sv = Solver(name=s, bootstrap_with=cnf); r = Sv.solve(); Sv.delete()
        log(f"{s}: {'a ' + str(K) + '-colouring EXISTS' if r else 'no ' + str(K) + '-colouring'} ({time.time() - ts:.0f}s)")
        unsat &= not r
    K1 = K + 1; var1 = lambda v, c: K1 * v + c + 1
    cnf1 = [[var1(v, c) for c in range(K1)] for v in range(n)] + [[-var1(i, c), -var1(j, c)] for i, j in E for c in range(K1)]
    Sv = Solver(name="kissat404", bootstrap_with=cnf1); r1 = Sv.solve(); m = set(l for l in (Sv.get_model() or []) if l > 0); Sv.delete()
    col = [next((c for c in range(K1) if var1(v, c) in m), -1) for v in range(n)] if r1 else None
    proper = bool(r1) and min(col) >= 0 and all(col[i] != col[j] for i, j in E)
    log(f"proper {K1}-colouring found and checked: {proper}")
    json.dump({"points_float": F.tolist(), "edges": E}, open(os.path.join(a.outdir, "certified_graph.json"), "w"))
    if unsat:
        log(f"RESULT: CERTIFIED: {n} points on the radius-1 sphere, not {K}-colourable"
            + (f" (chromatic number exactly {K1})" if proper else "")
            + f"; with the centre added: a unit-distance graph in R^3 that is not {K + 1}-colourable")
    else:
        log("RESULT: NOT CERTIFIED")


if __name__ == "__main__":
    main()
