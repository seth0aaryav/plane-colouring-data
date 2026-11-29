"""
Polymath16's route to r5 <= 1, tested at smaller radii.

Construction (Parts, Polymath16 thread 17, Feb 2021; notation rebuilt and checked against Parts' own vertex
counts): 4H4 is the 4-fold Minkowski sum of H4 = the 7-vertex wheel H rotated by j*arcsin(1/sqrt12), j = -4..4.
If the part of 4H4 inside a disk of radius R about the origin forces the origin (0,0) and the point (8/9, 0) to
get the SAME colour in every 4-colouring (a "mono-pair"), then two copies of it rotated about the origin by
theta = 2 arcsin(9/16) - so that the two far ends are exactly 1 apart - plus that one edge form a graph inside the
same disk that is not 4-colourable. (Its 5-colourability is a separate, easy check.) Polymath used R = 1.

This tool takes the exact 4H4 points inside the closed unit disk (file from the 4H4 reconstruction:
x = (x1 + x3 sqrt3 + x11 sqrt11 + x33 sqrt33)/2592, same for y), keeps those strictly inside |p| < R (or |p| <= 1
for R = 1), finds ALL unit-distance pairs exactly, peels points with <= 3 neighbours (never the two special
points; a point with <= 3 neighbours can always be coloured last, so peeling keeps every forcing relation), and
writes the mono-pair formula: 4-colourable with colour(0) = 0 and colour(8/9, 0) = 1? UNSATISFIABLE means the
pair is forced.

Usage: python -I tools/monopair.py POINTS4H4.txt R OUT_PREFIX     (R like 1, 995/1000, 99/100)
       then run a SAT solver on OUT_PREFIX.cnf (UNSAT = forced)
"""
import os, sys, time
from fractions import Fraction
import numpy as np
from scipy.spatial import cKDTree

DEN = 2592
# basis 1, s3, s11, s33 ; products: s3*s3 = 3, s11*s11 = 11, s3*s11 = s33, s3*s33 = 3 s11, s11*s33 = 11 s3, s33*s33 = 33
_T = {(0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3), (1, 1): (3, 0), (1, 2): (1, 3), (1, 3): (3, 2),
      (2, 2): (11, 0), (2, 3): (11, 1), (3, 3): (33, 0)}


def mul(a, b):
    r = [0, 0, 0, 0]
    for i in range(4):
        if a[i]:
            for j in range(4):
                if b[j]:
                    c, k = _T[(min(i, j), max(i, j))]
                    r[k] += c * a[i] * b[j]
    return r


def sq_norm_num(p):
    """DEN^2 * |p|^2 as an exact element (4 integers) for p = (x[4], y[4]) numerators over DEN."""
    x, y = p[:4], p[4:]
    return [u + v for u, v in zip(mul(x, x), mul(y, y))]


def value_bounds(e, scale):
    """Rigorous interval for (e0 + e1 s3 + e2 s11 + e3 s33) / scale using rational bounds on the square roots."""
    from math import isqrt
    def root_bounds(n, k=10 ** 30):
        r = isqrt(n * k * k)
        return Fraction(r, k), Fraction(r + 1, k)
    global _RB
    if "_RB" not in globals():
        _RB = [(Fraction(1), Fraction(1)), root_bounds(3), root_bounds(11), root_bounds(33)]
    rb = _RB
    lo = hi = Fraction(0)
    for c, (l, h) in zip(e, rb):
        if c >= 0:
            lo += c * l; hi += c * h
        else:
            lo += c * h; hi += c * l
    return lo / scale, hi / scale


def inside(p, R, closed):
    lo, hi = value_bounds(sq_norm_num(p), DEN * DEN)
    R2 = Fraction(R) ** 2
    if closed:
        if hi <= R2:
            return True
        if lo > R2:
            return False
    else:
        if hi < R2:
            return True
        if lo >= R2:
            return False
    e = sq_norm_num(p)                     # undecided only if |p|^2 = R^2 exactly with all irrational parts 0
    if e[1] == e[2] == e[3] == 0:
        v = Fraction(e[0], DEN * DEN)
        return v <= R2 if closed else v < R2
    raise ValueError("could not decide disk membership")


def sign_of(e, scale=1):
    """Exact sign of (e0 + e1 s3 + e2 s11 + e3 s33)."""
    if not any(e):
        return 0
    lo, hi = value_bounds(e, scale)
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise ValueError("sign undecided at 1e-30 precision")


def thresholds(rows):
    """Distinct exact values of DEN^2 |p|^2, sorted, with the number of points at or below each."""
    from functools import cmp_to_key
    vals = {}
    for r in rows:
        k = tuple(sq_norm_num(r)); vals[k] = vals.get(k, 0) + 1
    keys = sorted(vals, key=cmp_to_key(lambda a, b: sign_of([x - y for x, y in zip(a, b)])))
    out, c = [], 0
    for k in keys:
        c += vals[k]
        lo, hi = value_bounds(list(k), DEN * DEN)
        out.append((k, float((lo + hi) / 2) ** 0.5, c))
    return out


def main():
    src, R, out = sys.argv[1], sys.argv[2], sys.argv[3]
    t0 = time.time()
    rows = [list(map(int, l.split())) for l in open(src) if l.strip() and not l.startswith("#")]
    if R.startswith("sq:"):
        # closed threshold: every point with DEN^2 |p|^2 <= the given exact value (4 integers, comma separated)
        v = [int(c) for c in R[3:].split(",")]
        A = [r for r in rows if sign_of([a - b for a, b in zip(sq_norm_num(r), v)]) <= 0]
        closed, R = True, R
    else:
        R = Fraction(R); closed = R == 1
        A = [r for r in rows if inside(r, R, closed)]
    s3, s11, s33 = 3 ** 0.5, 11 ** 0.5, 33 ** 0.5
    Arr = np.array(A, dtype=np.float64)
    F = np.stack([Arr[:, 0] + Arr[:, 1] * s3 + Arr[:, 2] * s11 + Arr[:, 3] * s33,
                  Arr[:, 4] + Arr[:, 5] * s3 + Arr[:, 6] * s11 + Arr[:, 7] * s33], axis=1) / DEN
    n = len(A)
    idx = {tuple(r): i for i, r in enumerate(A)}
    z0 = idx.get((0,) * 8); z1 = idx.get((2304, 0, 0, 0, 0, 0, 0, 0))     # (0,0) and (8/9, 0) = 2304/2592
    assert z0 is not None and z1 is not None, "the two special points are not both inside"
    # unit-vector types: from all exact unit pairs at 800 sample points (every type occurs many times in 4H4);
    # then every edge is found by exact lookup p + u. A type missed by the sample can only drop edges, which makes
    # the graph easier to colour - so an UNSAT (forced) answer stays valid.
    tree = cKDTree(F); rng = np.random.default_rng(1); U = set()
    for i in rng.choice(n, size=min(800, n), replace=False):
        for j in tree.query_ball_point(F[i], 1 + 1e-7):
            if abs(np.hypot(*(F[i] - F[j])) - 1) < 1e-7:
                d = tuple(a - b for a, b in zip(A[j], A[i]))
                if d not in U and sq_norm_num(d) == [DEN * DEN, 0, 0, 0]:
                    U.add(d); U.add(tuple(-c for c in d))
    E = []
    for i, p in enumerate(A):
        for u in U:
            j = idx.get(tuple(a + b for a, b in zip(p, u)))
            if j is not None and j > i:
                E.append((i, j))
    print(f"  {len(U)} exact unit-vector types found", flush=True)
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    alive = set(range(n)); deg = [len(s) for s in adj]; keepers = {z0, z1}
    stack = [v for v in alive if deg[v] <= 3 and v not in keepers]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                deg[w] -= 1
                if deg[w] == 3 and w not in keepers:
                    stack.append(w)
    keep = sorted(alive); loc = {v: i for i, v in enumerate(keep)}
    Ek = [(loc[i], loc[j]) for i, j in E if i in alive and j in alive]
    m = len(keep)
    cl = [[4 * v + c + 1 for c in range(4)] for v in range(m)] + [[-(4 * i + c + 1), -(4 * j + c + 1)] for i, j in Ek for c in range(4)]
    cl += [[4 * loc[z0] + 1], [4 * loc[z1] + 2]]
    with open(out + ".cnf", "w") as f:
        f.write(f"p cnf {4 * m} {len(cl)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cl))
    with open(out + "_points.txt", "w") as f:
        f.write(f"# {m} points of 4H4 with |p| {'<=' if closed else '<'} {R}, peeled; x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
        f.write("".join(" ".join(map(str, A[v])) + "\n" for v in keep))
    rad = float(np.hypot(F[keep, 0], F[keep, 1]).max())
    print(f"R = {R} ({'closed' if closed else 'open'}): {n} points of 4H4 inside, {len(E)} exact unit edges; after peeling {m} points, "
          f"{len(Ek)} edges, max |p| = {rad:.6f}; special points kept: (0,0) and (8/9,0); wrote {out}.cnf ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "--thresholds":
        rows = [list(map(int, l.split())) for l in open(sys.argv[2]) if l.strip() and not l.startswith("#")]
        T = thresholds(rows)
        with open(sys.argv[3], "w") as f:
            f.write("# index  radius  points_with_|p|<=radius  exact 2592^2*|p|^2 = e0 + e1 sqrt3 + e2 sqrt11 + e3 sqrt33\n")
            for i, (k, r, c) in enumerate(T):
                f.write(f"{i} {r:.12f} {c} {','.join(map(str, k))}\n")
        print(f"{len(T)} distinct radii; largest {T[-1][1]:.12f}; points {T[-1][2]}")
    else:
        main()
