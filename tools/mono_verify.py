"""
Independent check of a "pair NOT forced" answer: rebuild the exact induced graph of 4H4 inside the closed disk
|p|^2 <= v from the point file alone, take the solver's colouring of the peeled graph, colour the peeled points
back in (each had <= 3 coloured neighbours when it was removed), and check edge by edge that the result is a
proper 4-colouring of the WHOLE induced graph in which (0,0) and (8/9,0) get different colours.

Edges here are found from a fresh sample of exact unit-vector types (different random seed from monopair.py),
then by exact lookup; any edge found is checked exactly.

Usage: python -I tools/mono_verify.py POINTS4H4.txt sq:e0,e1,e2,e3 KEPT_POINTS.txt MODEL
"""
import sys
import numpy as np
from scipy.spatial import cKDTree
HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__)); sys.path.insert(0, HERE)
from monopair import sq_norm_num, sign_of, DEN


def main():
    src, thr, keptf, modelf = sys.argv[1:5]
    v = [int(c) for c in thr[3:].split(",")]
    rows = [list(map(int, l.split())) for l in open(src) if l.strip() and not l.startswith("#")]
    A = [r for r in rows if sign_of([a - b for a, b in zip(sq_norm_num(r), v)]) <= 0]
    n = len(A); idx = {tuple(r): i for i, r in enumerate(A)}
    s3, s11, s33 = 3 ** 0.5, 11 ** 0.5, 33 ** 0.5
    X = np.array(A, dtype=np.float64)
    F = np.stack([X[:, 0] + X[:, 1] * s3 + X[:, 2] * s11 + X[:, 3] * s33, X[:, 4] + X[:, 5] * s3 + X[:, 6] * s11 + X[:, 7] * s33], 1) / DEN
    tree = cKDTree(F); rng = np.random.default_rng(12345); U = set()
    for i in rng.choice(n, size=min(1500, n), replace=False):
        for j in tree.query_ball_point(F[i], 1 + 1e-7):
            if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-7:
                d = tuple(a - b for a, b in zip(A[j], A[i]))
                if d not in U and sq_norm_num(d) == [DEN * DEN, 0, 0, 0]:
                    U.add(d); U.add(tuple(-c for c in d))
    E = set()
    for i, p in enumerate(A):
        for u in U:
            j = idx.get(tuple(a + b for a, b in zip(p, u)))
            if j is not None and j > i:
                assert sq_norm_num([a - b for a, b in zip(A[j], A[i])]) == [DEN * DEN, 0, 0, 0]
                E.add((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    kept = [tuple(map(int, l.split())) for l in open(keptf) if l.strip() and not l.startswith("#")]
    model = [int(x) for x in open(modelf).read().split()]
    true = {l for l in model if l > 0}
    col = {}
    for k, p in enumerate(kept):
        cs = [c for c in range(4) if 4 * k + c + 1 in true]
        col[idx[p]] = cs[0]
    # colour the peeled points back in: repeatedly colour any uncoloured point whose coloured neighbours leave a colour free
    left = set(range(n)) - set(col)
    while left:
        prog = False
        for w in list(left):
            used = {col[x] for x in adj[w] if x in col}
            free = [c for c in range(4) if c not in used]
            if free:
                col[w] = free[0]; left.discard(w); prog = True
        if not prog:
            print("could not colour the peeled points back in"); sys.exit(1)
    proper = all(col[i] != col[j] for i, j in E)
    z0 = idx[(0,) * 8]; z1 = idx[(2304, 0, 0, 0, 0, 0, 0, 0)]
    print(f"induced graph: {n} points, {len(E)} exact unit edges ({len(U)} unit-vector types from a fresh sample)")
    print(f"colouring proper on every edge: {proper}; uses {len(set(col.values()))} colours; colour(0,0) = {col[z0]}, colour(8/9,0) = {col[z1]}")
    ok = proper and col[z0] != col[z1]
    print("RESULT:", "VERIFIED - the pair is NOT forced in this graph (an explicit 4-colouring separates it)" if ok else "NOT verified")


if __name__ == "__main__":
    main()
