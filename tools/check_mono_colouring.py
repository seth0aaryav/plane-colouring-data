"""
Check 4-colourings of a gadget point set on its COMPLETE unit-distance graph (no SAT solver, no formula needed).

Points: 8 integers per line, x = (x1 + x3*sqrt3 + x11*sqrt11 + x33*sqrt33)/den and the same for y; den is read from
the header line "... )/den ...". Colourings: one colour 0-3 per line, in the order of the point file.

Edges are found from scratch, in exact integer arithmetic in Q(sqrt3, sqrt11):
  1. unit-vector types: every exact unit pair at a sample of points (|q - p|^2 = 1 decided exactly);
  2. every type is applied to every point (exact lookup), and every edge found is exact by construction;
  3. COMPLETENESS: a k-d tree counts, for every point, the points at floating-point distance within 1e-6 of 1 (an
     exact unit pair is always among them). Wherever that count is larger than the number of exact neighbours found,
     every pair in that annulus is decided exactly, and new edges (and types, re-applied to all points) are added.
     After this, every pair at distance exactly 1 is an edge.
Then each colouring must be proper on every edge. With --pair, (0,0) and (8/9,0) must get different colours (the
pair is NOT forced). With --centre, reports how many points y with 1/2 <= |y| < 1 get a colour different from
(0,0) in at least one of the colourings.
Usage: python -I tools/check_mono_colouring.py POINTS.txt COLOURING.txt [COLOURING.txt ...] [--pair] [--centre]
"""
import argparse, math, re, sys, time
import numpy as np
from scipy.spatial import cKDTree

# basis 1, s3, s11, s33: s3^2 = 3, s11^2 = 11, s3*s11 = s33, s3*s33 = 3 s11, s11*s33 = 11 s3, s33^2 = 33
TAB = {(0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3), (1, 1): (3, 0), (1, 2): (1, 3), (1, 3): (3, 2),
       (2, 2): (11, 0), (2, 3): (11, 1), (3, 3): (33, 0)}


def sq(a):
    r = [0, 0, 0, 0]
    for i in range(4):
        for j in range(4):
            if a[i] and a[j]:
                c, k = TAB[(min(i, j), max(i, j))]
                r[k] += c * a[i] * a[j]
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points"); ap.add_argument("colourings", nargs="+")
    ap.add_argument("--pair", action="store_true"); ap.add_argument("--centre", action="store_true")
    ap.add_argument("--sample", type=int, default=2000)
    a = ap.parse_args(); t0 = time.time()
    den, P = None, []
    for l in open(a.points):
        if l.startswith("#"):
            m = re.search(r"\)\s*/\s*(\d+)", l)
            den = den or (int(m.group(1)) if m else None)
        elif l.strip():
            P.append(tuple(map(int, l.split())))
    assert den, "no denominator in the header"
    n = len(P); idx = {p: i for i, p in enumerate(P)}
    assert len(idx) == n, "repeated points"
    D2 = [den * den, 0, 0, 0]
    unit = lambda d: [u + v for u, v in zip(sq(d[:4]), sq(d[4:]))] == D2
    s = np.array([1, math.sqrt(3), math.sqrt(11), math.sqrt(33)])
    A = np.array(P, dtype=np.float64)
    F = np.stack([A[:, :4] @ s, A[:, 4:] @ s], axis=1) / den
    tree = cKDTree(F)
    adj = [set() for _ in range(n)]
    types = set()

    def scan(i):                                   # all exact unit neighbours of point i, by brute force
        nb = np.array(tree.query_ball_point(F[i], 1 + 1e-6))
        d = np.hypot(F[nb, 0] - F[i, 0], F[nb, 1] - F[i, 1])
        for j in nb[np.abs(d - 1) < 1e-6]:
            j = int(j)
            if j != i and j not in adj[i]:
                u = tuple(x - y for x, y in zip(P[j], P[i]))
                if unit(u):
                    adj[i].add(j); adj[j].add(i); types.add(u); types.add(tuple(-c for c in u))

    def apply(T):
        for i, p in enumerate(P):
            for u in T:
                j = idx.get(tuple(x + y for x, y in zip(p, u)))
                if j is not None:
                    adj[i].add(j); adj[j].add(i)

    rng = np.random.default_rng(7)
    for i in rng.choice(n, size=min(a.sample, n), replace=False):
        scan(int(i))
    apply(set(types))
    ann = tree.query_ball_point(F, 1 + 1e-6, return_length=True) - tree.query_ball_point(F, 1 - 1e-6, return_length=True)
    deg = np.array([len(x) for x in adj])
    assert not (deg > ann).any()
    bad = np.nonzero(ann > deg)[0]
    t_before = len(types)
    for i in bad:
        scan(int(i))
    if len(types) > t_before:
        apply(set(types))
    m = sum(len(x) for x in adj) // 2
    print(f"{a.points}: {n} points, den {den}; {len(types)} unit-vector types; {m} exact unit edges; "
          f"{len(bad)} points had extra near-unit pairs and were scanned exhaustively ({time.time() - t0:.0f}s)")
    print("edge set COMPLETE: every pair within 1e-6 of distance 1 has been decided exactly")
    r = np.hypot(F[:, 0], F[:, 1]); z0 = idx[(0,) * 8]; z1 = idx.get((8 * den // 9,) + (0,) * 7)
    cand = [i for i in range(n) if 0.5 - 1e-9 <= r[i] < 1 and i != z0]
    covered, ok = set(), True
    for cf in a.colourings:
        col = [int(x) for x in open(cf).read().split()]
        good = len(col) == n and all(0 <= c <= 3 for c in col)
        bad_e = sum(1 for i in range(n) for j in adj[i] if j > i and col[i] == col[j]) if good else -1
        msg = f"{cf}: {'proper on all ' + str(m) + ' edges' if bad_e == 0 else 'NOT PROPER (' + str(bad_e) + ' bad edges)'}"
        ok &= bad_e == 0
        if a.pair:
            sep = z1 is not None and col[z0] != col[z1]
            msg += f"; (0,0) has colour {col[z0]}, (8/9,0) colour {col[z1] if z1 is not None else 'absent'} -> pair separated: {sep}"
            ok &= sep
        if a.centre and bad_e == 0:
            covered |= {i for i in cand if col[i] != col[z0]}
        print(msg)
    if a.centre:
        print(f"points y with 1/2 <= |y| < 1: {len(cand)}; given a colour different from (0,0) by some colouring: "
              f"{len(covered)}; never: {len(cand) - len(covered)}")
        ok &= len(covered) == len(cand)
    print("RESULT:", "ALL CHECKS PASSED" if ok else "CHECK FAILED", f"({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
