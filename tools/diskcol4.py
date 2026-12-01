"""
Lower bound side of r5: search for an explicit 4-colouring of the closed disk of radius R.

A colouring is given by k sites with colours. The pieces are the Voronoi cells of the sites, clipped to a rational
polygon P that contains the closed disk of radius R (centre 0). It is VALID if
  (1) every piece has diameter < 1, and
  (2) any two pieces with the same colour are at distance > 1.
Then no two points of P (hence of the disk) at distance exactly 1 get the same colour: two points of one piece are at
distance < 1 by (1); points of two different same-coloured pieces are at distance > 1 by (2). A point on the common
boundary of several pieces is given the colour of any one of them; (2) forces those pieces to have different colours
(same-coloured pieces cannot touch), and the argument above applies to the piece chosen. So a valid colouring shows
that every unit-distance graph in the disk is 4-colourable, i.e. r5 > R.

Search: simulated annealing on site positions and colours, minimising
  sum over pieces of max(0, diam - (1 - eps))^2 + sum over same-coloured pairs of max(0, (1 + eps) - dist)^2   (floats).
Exact check (--verify, and after every float success): sites rounded to rationals, cells computed with Fractions,
conditions (1) and (2) checked exactly on squared distances, and P checked to contain the disk exactly.
Nothing counts without the exact check.

Usage: python -I tools/diskcol4.py OUTDIR --R 0.8 [--k 12] [--minutes 10] [--seed 1] [--step 0.005]
       python -I tools/diskcol4.py --selftest
"""
import argparse, json, math, os, random, sys, time
from fractions import Fraction as Fr

NPOLY = 48           # sides of the containing polygon


# ---------------- geometry (generic: floats or Fractions) ----------------
def clip(poly, a, b, c):
    """keep the part of poly with a*x + b*y <= c (Sutherland-Hodgman)."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def cells(sites, P):
    res = []
    for i, s in enumerate(sites):
        poly = list(P)
        for j, t in enumerate(sites):
            if i == j:
                continue
            # |x - s|^2 <= |x - t|^2  <=>  2 (t - s) . x <= |t|^2 - |s|^2
            a, b = 2 * (t[0] - s[0]), 2 * (t[1] - s[1])
            c = (t[0] ** 2 + t[1] ** 2) - (s[0] ** 2 + s[1] ** 2)
            poly = clip(poly, a, b, c)
            if not poly:
                break
        res.append(poly)
    return res


def diam2(poly):
    return max(((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p in poly for q in poly), default=0)


def seg_pt2(p, a, b):
    """squared distance from point p to segment ab (exact for Fractions)."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = dx * dx + dy * dy
    if L == 0:
        return (p[0] - a[0]) ** 2 + (p[1] - a[1]) ** 2
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L
    t = min(max(t, 0), 1)
    qx, qy = a[0] + t * dx, a[1] + t * dy
    return (p[0] - qx) ** 2 + (p[1] - qy) ** 2


def poly_dist2(A, B):
    """squared distance between two convex polygons (0 if they touch or overlap)."""
    def inside(p, poly):
        sgn = 0
        for i in range(len(poly)):
            a, b = poly[i], poly[(i + 1) % len(poly)]
            cr = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
            if cr != 0:
                if sgn == 0:
                    sgn = 1 if cr > 0 else -1
                elif (cr > 0) != (sgn > 0):
                    return False
        return True
    if any(inside(p, B) for p in A) or any(inside(p, A) for p in B):
        return 0
    best = None
    for X, Y in ((A, B), (B, A)):
        for p in X:
            for i in range(len(Y)):
                d = seg_pt2(p, Y[i], Y[(i + 1) % len(Y)])
                best = d if best is None or d < best else best
    return best


def polygon_float(R):
    s = R / math.cos(math.pi / NPOLY) * 1.0005
    return [(s * math.cos(2 * math.pi * i / NPOLY), s * math.sin(2 * math.pi * i / NPOLY)) for i in range(NPOLY)]


def polygon_exact(R):
    """rational polygon containing the closed disk of radius R (checked exactly)."""
    R = Fr(R).limit_denominator(10 ** 6)
    s = Fr(R) / Fr(math.cos(math.pi / NPOLY)).limit_denominator(10 ** 9) * Fr(10006, 10000)
    P = [(Fr(math.cos(2 * math.pi * i / NPOLY)).limit_denominator(10 ** 9) * s,
          Fr(math.sin(2 * math.pi * i / NPOLY)).limit_denominator(10 ** 9) * s) for i in range(NPOLY)]
    for i in range(NPOLY):          # every edge line is at distance >= R from the origin
        a, b = P[i], P[(i + 1) % NPOLY]
        cr = a[0] * b[1] - a[1] * b[0]
        L = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
        assert cr > 0 and cr * cr >= R * R * L, "containing polygon check failed"
    return P


# ---------------- objective and exact check ----------------
def penalty(sites, cols, P, eps):
    C = cells(sites, P); f = 0.0
    for i, c in enumerate(C):
        if c:
            d = math.sqrt(diam2(c)); f += max(0.0, d - (1 - eps)) ** 2
    for i in range(len(C)):
        for j in range(i + 1, len(C)):
            if cols[i] == cols[j] and C[i] and C[j]:
                d = math.sqrt(poly_dist2(C[i], C[j])); f += max(0.0, (1 + eps) - d) ** 2
    return f


def verify(sites, cols, R):
    """exact check; returns (ok, message)."""
    P = polygon_exact(R)
    S = [(Fr(x).limit_denominator(10 ** 6), Fr(y).limit_denominator(10 ** 6)) for x, y in sites]
    C = cells(S, P)
    for i, c in enumerate(C):
        if c and not diam2(c) < 1:
            return False, f"piece {i} has diameter >= 1"
    for i in range(len(C)):
        for j in range(i + 1, len(C)):
            if cols[i] == cols[j] and C[i] and C[j] and not poly_dist2(C[i], C[j]) > 1:
                return False, f"pieces {i} and {j} share colour {cols[i]} but are at distance <= 1"
    return True, f"VALID exact 4-colouring of the closed disk of radius {Fr(R).limit_denominator(10 ** 6)} ({len(S)} pieces)"


# ---------------- search ----------------
def anneal(R, k, minutes, rng, eps=0.002, log=print):
    P = polygon_float(R); t0 = time.time()
    best_all = None
    while time.time() - t0 < 60 * minutes:
        sites = [(rng.uniform(-R, R), rng.uniform(-R, R)) for _ in range(k)]
        cols = [rng.randrange(4) for _ in range(k)]
        f = penalty(sites, cols, P, eps); T = 0.05
        for it in range(6000):
            if f == 0 or time.time() - t0 > 60 * minutes:
                break
            ns, nc = list(sites), list(cols); i = rng.randrange(k)
            if rng.random() < 0.25:
                nc[i] = rng.randrange(4)
            else:
                ns[i] = (ns[i][0] + rng.gauss(0, 0.08 * R), ns[i][1] + rng.gauss(0, 0.08 * R))
            nf = penalty(ns, nc, P, eps)
            if nf <= f or rng.random() < math.exp(-(nf - f) / T):
                sites, cols, f = ns, nc, nf
            T *= 0.999
        if best_all is None or f < best_all[0]:
            best_all = (f, sites, cols)
        if f == 0:
            ok, msg = verify(sites, cols, R)
            if ok:
                return sites, cols, msg
            log(f"  float solution failed the exact check ({msg}); continuing")
    return None, None, f"no valid colouring found for R = {R} in {minutes} min (best penalty {best_all[0]:.2e})"


def selftest():
    ok = True
    v, m = verify([(0.0, 0.0)], [0], 0.45)                       # one piece: diameter < 1 for R = 0.45
    ok &= v; print("R = 0.45, one piece, accepted:", v, "-", m)
    v, m = verify([(0.0, 0.0)], [0], 0.6)                        # one piece of diameter > 1: must be rejected
    ok &= not v; print("R = 0.6, one piece, rejected:", not v, "-", m)
    v, m = verify([(-0.3, 0), (0.3, 0)], [0, 0], 0.45)            # two touching pieces of the same colour: rejected
    ok &= not v; print("two touching same-colour pieces rejected:", not v, "-", m)
    v, m = verify([(-0.3, 0), (0.3, 0)], [0, 1], 0.55)            # two halves of a radius-0.55 disk, colours 0/1
    print("R = 0.55, two halves (diameter about 1.1 each) rejected:", not v, "-", m); ok &= not v
    print("SELFTEST", "PASSED" if ok else "FAILED"); return ok


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("outdir", nargs="?"); ap.add_argument("--R", type=float, default=0.8)
    ap.add_argument("--k", type=int, default=12); ap.add_argument("--minutes", type=float, default=10)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--step", type=float, default=0.005)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    os.makedirs(a.outdir, exist_ok=True); rng = random.Random(a.seed); t0 = time.time()
    log = lambda m: print(f"[{time.strftime('%H:%M:%S')} +{(time.time() - t0) / 60:6.1f}m] {m}", flush=True)
    R = a.R
    while True:
        log(f"R = {R:.4f}, k = {a.k}: searching ({a.minutes} min)")
        sites, cols, msg = anneal(R, a.k, a.minutes, rng, log=log)
        log(msg)
        if sites is None:
            break
        f = os.path.join(a.outdir, f"colouring_R{R:.4f}_k{a.k}.json")
        json.dump({"R": R, "sites": [[str(Fr(x).limit_denominator(10 ** 6)), str(Fr(y).limit_denominator(10 ** 6))] for x, y in sites],
                   "colours": cols, "check": msg}, open(f, "w"), indent=1)
        log(f"saved {f}")
        R = round(R + a.step, 4)


if __name__ == "__main__":
    main()
