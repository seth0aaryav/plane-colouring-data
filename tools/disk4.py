"""
Search for a 4-colouring of a closed disk with no two points of the same colour at distance exactly 1.

If one exists for radius R, then every unit-distance graph inside that disk is 4-colourable, so
r_5 >= R. Polymath16 showed r_5 > 0.86947; beating that number is the goal.

The colouring: M sites with colours 1..4; each site owns its Voronoi cell, clipped to a convex
polygon that contains the disk. Cells are closed convex polygons covering the disk. The colouring
is valid if
  * every cell has diameter < 1, and
  * for every two cells of the same colour, either all their distances are < 1 (max < 1) or all are
    > 1 (min > 1).
Then points on shared boundaries can go to either cell, and no colour class contains distance 1.

search : float local search with a growing radius (fast, not a proof)
verify : the same construction in exact rational arithmetic - this is the proof

Usage:
  python -I tools/disk4.py search OUT.json --sites 9 --seed 0 [--start-radius 0.80] [--minutes 120]
  python -I tools/disk4.py verify OUT.json
"""

import argparse
import json
import math
import random
import sys
import time
from fractions import Fraction

NPOLY = 96


# ---------------- geometry (works for float and Fraction) ----------------

def clip(poly, a, b, c):
    """Keep the part of convex polygon `poly` with a*x + b*y <= c."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp = a * p[0] + b * p[1] - c
        fq = a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def cells(sites, boundary):
    res = []
    for i, (xi, yi) in enumerate(sites):
        poly = boundary
        for j, (xj, yj) in enumerate(sites):
            if i != j and poly:
                poly = clip(poly, xj - xi, yj - yi, (xj * xj + yj * yj - xi * xi - yi * yi) / 2)
        res.append(poly)
    return res


def d2(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2


def seg_d2(p, a, b):
    """Squared distance from point p to segment ab."""
    vx, vy = b[0] - a[0], b[1] - a[1]
    L = vx * vx + vy * vy
    if L == 0:
        return d2(p, a)
    t = ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / L
    t = 0 if t < 0 else (1 if t > 1 else t)
    return d2(p, (a[0] + t * vx, a[1] + t * vy))


def max_d2(P, Q):
    return max(d2(p, q) for p in P for q in Q)


def min_d2(P, Q):
    """Squared distance between two convex polygons that do not overlap (Voronoi cells)."""
    best = None
    for A, B in ((P, Q), (Q, P)):
        for p in A:
            for i in range(len(B)):
                v = seg_d2(p, B[i], B[(i + 1) % len(B)])
                if best is None or v < best:
                    best = v
    return best


def float_boundary(R):
    Rc = R / math.cos(math.pi / NPOLY) * (1 + 1e-12)
    return [(Rc * math.cos(2 * math.pi * k / NPOLY), Rc * math.sin(2 * math.pi * k / NPOLY)) for k in range(NPOLY)]


# ---------------- float search ----------------

def violation(sites, cols, R, m=1e-6):
    C = cells(sites, float_boundary(R))
    v = 0.0
    for i, P in enumerate(C):
        if not P:
            continue
        v += max(0.0, math.sqrt(max_d2(P, P)) - (1 - m))
    for i in range(len(C)):
        for j in range(i + 1, len(C)):
            if cols[i] != cols[j] or not C[i] or not C[j]:
                continue
            dmax = math.sqrt(max_d2(C[i], C[j]))
            dmin = math.sqrt(min_d2(C[i], C[j]))
            v += min(max(0.0, dmax - (1 - m)), max(0.0, (1 + m) - dmin))
    return v


def search(args):
    rng = random.Random(args.seed)
    M = args.sites
    R = args.start_radius
    best = None
    t_end = time.time() + 60 * args.minutes
    while time.time() < t_end:
        # random start inside the disk
        sites = []
        while len(sites) < M:
            x, y = rng.uniform(-R, R), rng.uniform(-R, R)
            if x * x + y * y <= R * R:
                sites.append((x, y))
        cols = [rng.randrange(4) for _ in range(M)]
        r = R if best is None else best["radius"] * 0.97
        v = violation(sites, cols, r)
        T = 0.02
        stall = 0
        while time.time() < t_end and stall < 4000:
            if v == 0:
                if best is None or r > best["radius"]:
                    best = {"radius": r, "sites": sites, "colours": cols, "sites_count": M}
                    json.dump(best, open(args.out, "w"))
                    print(f"[{time.strftime('%H:%M:%S')}] valid colouring for radius {r:.5f} "
                          f"(sites {M}, seed {args.seed})", flush=True)
                f = (r + 0.001) / r
                r += 0.001
                sites = [(x * f, y * f) for x, y in sites]
                v = violation(sites, cols, r)
                stall = 0
                continue
            s2, c2 = list(sites), list(cols)
            k = rng.randrange(M)
            if rng.random() < 0.15:
                c2[k] = rng.randrange(4)
            else:
                step = rng.choice((0.002, 0.01, 0.05))
                s2[k] = (s2[k][0] + rng.gauss(0, step), s2[k][1] + rng.gauss(0, step))
            v2 = violation(s2, c2, r)
            if v2 <= v or rng.random() < math.exp(-(v2 - v) / T):
                if v2 < v - 1e-12:
                    stall = 0
                else:
                    stall += 1
                sites, cols, v = s2, c2, v2
            else:
                stall += 1
            T = max(1e-6, T * 0.999)
    print(f"[{time.strftime('%H:%M:%S')}] SEARCH_DONE best radius "
          f"{best['radius'] if best else None}", flush=True)


# ---------------- exact verification ----------------

def verify(path):
    data = json.load(open(path))
    R = Fraction(data["radius"]).limit_denominator(10 ** 6)
    # rational convex polygon containing the closed disk: tangent lines at NPOLY rational directions
    dirs = []
    for k in range(NPOLY):
        a = 2 * math.pi * k / NPOLY
        dirs.append((Fraction(math.cos(a)).limit_denominator(10 ** 9), Fraction(math.sin(a)).limit_denominator(10 ** 9)))
    # half-planes u.x <= h with h = R*|u| rounded up (rational): contains the disk exactly
    big = Fraction(10)
    boundary = [(big, big), (-big, big), (-big, -big), (big, -big)]
    for ux, uy in dirs:
        n2 = ux * ux + uy * uy
        h = R * Fraction(math.sqrt(n2)).limit_denominator(10 ** 9)
        while h * h < R * R * n2:              # make sure h >= R*|u| exactly
            h += Fraction(1, 10 ** 9)
        boundary = clip(boundary, ux, uy, h)
    sites = [(Fraction(x).limit_denominator(10 ** 9), Fraction(y).limit_denominator(10 ** 9)) for x, y in data["sites"]]
    cols = data["colours"]
    C = cells(sites, boundary)
    ok = True
    worst_diam = Fraction(0)
    for P in C:
        if P:
            dm = max_d2(P, P)
            worst_diam = max(worst_diam, dm)
            if dm >= 1:
                ok = False
    margin = []
    for i in range(len(C)):
        for j in range(i + 1, len(C)):
            if cols[i] != cols[j] or not C[i] or not C[j]:
                continue
            dmax, dmin = max_d2(C[i], C[j]), min_d2(C[i], C[j])
            if not (dmax < 1 or dmin > 1):
                ok = False
            margin.append(min(abs(float(dmax) - 1), abs(float(dmin) - 1)))
    print(f"radius {R} = {float(R):.6f}; {len(sites)} sites; largest cell diameter {math.sqrt(float(worst_diam)):.6f}; "
          f"tightest same-colour margin {min(margin) if margin else None}")
    print("RESULT:", "VALID 4-colouring of the closed disk (exact arithmetic)" if ok else "NOT VALID")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["search", "verify"])
    ap.add_argument("out")
    ap.add_argument("--sites", type=int, default=9)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--start-radius", type=float, default=0.80)
    ap.add_argument("--minutes", type=float, default=120)
    args = ap.parse_args()
    if args.mode == "search":
        search(args)
    else:
        sys.exit(0 if verify(args.out) else 1)


if __name__ == "__main__":
    main()
