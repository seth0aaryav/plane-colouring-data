"""
Joint union of the two copies of Parts' gadget used for r5 < 1 (1 Dec 2026, brainstorm idea 2).

Copy 1: open 4H4 (pair_cegar.PC.O) and its 54 circle points (PC.SPOKES), 8 integers per point over 2592:
x = (x1 + x3 sqrt3 + x11 sqrt11 + x33 sqrt33)/2592, y likewise. Copy 2: the mirror image rotated by theta,
b -> e^{i theta} conj(b), cos theta = 47/128, sin theta = 45 sqrt7/128 (theta = 2 arcsin(9/16)), so that
(8/9, 0) and its image are at distance exactly 1. Only the centre is shared.

Cross edges p ~ image(b) (p, b points of copy 1): |p - e^{i theta} conj b|^2
  = |p|^2 + |b|^2 - 2 cos(theta) Re(p b) - 2 sin(theta) Im(p b).
Since sqrt7 is independent of Q(sqrt3, sqrt11), this equals 1 exactly iff Im(p b) = 0 and
|p|^2 + |b|^2 - (47/64) Re(p b) = 1. Candidates come from bucketing the points by their line through the centre; every pair is then decided exactly with
integer arithmetic in Q(sqrt3, sqrt11). Writes OUTDIR/cross_edges.txt (one line per edge: index of p in copy 1,
index of b in copy 1 whose image is the endpoint; indices 0..n-1 = open 4H4, n.. = circle points in PC.SPOKES order).
Usage: python -I tools/joint_union.py OUTDIR
"""
import math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
from scipy.spatial import cKDTree
import pair_cegar as PC

D = 2592


def mul(a, b):
    """(a1 + a3 s3 + a11 s11 + a33 s33)(b1 + ...) in the basis 1, s3, s11, s33 (integer coefficients)"""
    a1, a3, a11, a33 = a; b1, b3, b11, b33 = b
    return (a1 * b1 + 3 * a3 * b3 + 11 * a11 * b11 + 33 * a33 * b33,
            a1 * b3 + a3 * b1 + 11 * a11 * b33 + 11 * a33 * b11,
            a1 * b11 + a11 * b1 + 3 * a3 * b33 + 3 * a33 * b3,
            a1 * b33 + a33 * b1 + a3 * b11 + a11 * b3)


def add(*vs):
    return tuple(sum(t) for t in zip(*vs))


def scale(k, v):
    return tuple(k * t for t in v)


def is_cross_edge(p, b):
    px, py, bx, by = p[:4], p[4:], b[:4], b[4:]
    im = add(mul(px, by), mul(py, bx))                         # Im(p b), denominator D^2
    if any(im): return False
    re = add(mul(px, bx), scale(-1, mul(py, by)))              # Re(p b)
    norm = add(mul(px, px), mul(py, py), mul(bx, bx), mul(by, by))
    lhs = add(scale(64, norm), scale(-47, re))                 # 64(|p|^2 + |b|^2) - 47 Re(p b) = 64 D^2 ?
    return lhs == (64 * D * D, 0, 0, 0)


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    P1 = list(PC.O) + list(PC.SPOKES); n = len(PC.O)
    F1 = np.array([PC.flt(p) for p in P1])
    c, s = 47 / 128, 45 * math.sqrt(7) / 128
    F2 = np.column_stack([c * F1[:, 0] + s * F1[:, 1], s * F1[:, 0] - c * F1[:, 1]])     # e^{i theta} conj(b)
    # Im(p b) = 0 forces arg p + arg b = 0 (mod pi): b lies on the mirror image of p's line through the centre.
    # Bucket the points by line (angle mod pi) and compare each point only with the mirror bucket.
    M = int(round(math.pi * 1e8))
    key = lambda a: int(round((a % math.pi) * 1e8)) % M
    ang = np.arctan2(F1[:, 1], F1[:, 0])
    buckets = {}
    for j in range(len(P1)):
        if j != PC.Z0: buckets.setdefault(key(ang[j]), []).append(j)
    pairs = []
    for i in range(len(P1)):
        if i == PC.Z0: continue
        mk = key(-ang[i])
        for kk in (mk - 1, mk, mk + 1):                   # tolerate rounding at the bucket edge
            for j in buckets.get(kk % M, ()):
                d = math.hypot(*(F1[i] - F2[j]))
                if abs(d - 1) < 1e-6:
                    pairs.append((i, j))
    exact = [(i, j) for i, j in pairs if is_cross_edge(P1[i], P1[j])]
    kind = lambda i: "O" if i < n else "C"
    from collections import Counter
    cnt = Counter(kind(i) + "-" + kind(j) for i, j in exact)
    z1 = P1.index(next(p for p in P1 if p == (2304, 0, 0, 0, 0, 0, 0, 0)))
    print(f"copy 1: {n} open points + {len(PC.SPOKES)} circle points; float candidates at distance 1: {len(pairs)}; "
          f"exact cross edges: {len(exact)} ({dict(cnt)})")
    print(f"(8/9,0) ~ its own image: {(z1, z1) in set(exact)}")
    rad = sorted(round(float(np.hypot(*F1[i])), 3) for i, j in exact)
    print(f"radii of copy-1 endpoints: min {rad[0] if rad else '-'}, max {rad[-1] if rad else '-'}; "
          f"distinct copy-1 endpoints {len({i for i, j in exact})}, copy-2 endpoints {len({j for i, j in exact})}")
    with open(os.path.join(out, "cross_edges.txt"), "w") as f:
        f.write(f"# cross edges between copy 1 and copy 2 (mirror image rotated by 2 arcsin(9/16)); i j = copy-1 index of the "
                f"endpoint in copy 1, copy-1 index of the point whose image is the endpoint in copy 2; n = {n}\n")
        f.write("".join(f"{i} {j}\n" for i, j in exact))


if __name__ == "__main__":
    main()
