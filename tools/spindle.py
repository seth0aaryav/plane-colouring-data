"""
Spindling inside a disk: add rotated copies of the graph about the disk's centre.

The Moser spindle and the de Grey / Polymath constructions all gain their strength from rotating a
copy of a graph about one of its points by an angle that creates new unit-distance edges between the
copy and the original. Rotating about the CENTRE of the disk keeps every point inside the disk.

Here the centre C is a point of Shukla's G8168 (so rotations are exact in Q(sqrt3, sqrt5, sqrt11)),
the rotation angles are those of the exact unit vectors, and the copies that create the most new
unit-distance edges (per new point) are added greedily. The union is written as a seed file for
tools/cegar_disk.py, which grows it further until it is not 4-colourable.

Usage: python -I tools/spindle.py OUT_POINTS.txt --radius 0.99 [--units runs/units_expanded.txt]
                                  [--copies 4] [--near 0.4376726 -0.3379010]
Prints the exact centre to use (a rational approximation is fine for certify.py if the radius
is padded by 1e-8).
"""

import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import udg

ANC = os.path.join(ROOT, "data", "shukla_2611.06269", "anc")


def fmul(p, q):
    r = [0] * udg.NB
    for m in range(udg.NB):
        if p[m]:
            for n in range(udg.NB):
                if q[n]:
                    r[m ^ n] += p[m] * q[n] * udg.COEF[m][n]
    return r


def cmul(z, a):
    re = [x - y for x, y in zip(fmul(z[:8], a[:8]), fmul(z[8:], a[8:]))]
    im = [x + y for x, y in zip(fmul(z[:8], a[8:]), fmul(a[:8], z[8:]))]
    v = re + im
    if any(c % udg.DEN for c in v):
        return None
    return tuple(c // udg.DEN for c in v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--radius", type=float, required=True)
    ap.add_argument("--units", default=os.path.join(ROOT, "runs", "units_expanded.txt"))
    ap.add_argument("--copies", type=int, default=4)
    ap.add_argument("--near", type=float, nargs=2, default=[0.4376726, -0.3379010])
    a = ap.parse_args()
    A = udg.load_points(os.path.join(ANC, "g8168.txt"))
    F = udg.to_float(A)
    ci = int(np.argmin(np.hypot(F[:, 0] - a.near[0], F[:, 1] - a.near[1])))
    C = tuple(A[ci].tolist())
    cx, cy = F[ci]
    print(f"centre: point {ci} of G8168 at ({cx:.7f}, {cy:.7f})", flush=True)
    U = np.loadtxt(a.units, dtype=np.int64, ndmin=2)
    Ut = [tuple(u) for u in U.tolist()]
    r2 = (a.radius - 1e-7) ** 2
    inside = lambda f: (f[0] - cx) ** 2 + (f[1] - cy) ** 2 < r2
    S = {tuple(r) for r, f in zip(A.tolist(), F) if inside(f)}
    print(f"radius {a.radius}: {len(S)} points of G8168 inside", flush=True)
    Cv = np.array(C, dtype=np.int64)
    rel = [tuple((np.array(p, dtype=np.int64) - Cv).tolist()) for p in sorted(S)]

    def edges_between(new, base):
        cnt = 0
        for p in new:
            pa = np.array(p, dtype=np.int64)
            for u in Ut:
                if tuple((pa + np.array(u, dtype=np.int64)).tolist()) in base:
                    cnt += 1
        return cnt

    chosen = []
    current = set(S)
    for k in range(a.copies):
        best = None
        for wi, w in enumerate(Ut):
            img = set()
            for d in rel:
                rd = cmul(w, d)
                if rd is None:
                    continue
                q = tuple((Cv + np.array(rd, dtype=np.int64)).tolist())
                if q not in current:
                    img.add(q)
            if len(img) < 50:
                continue
            # score on a sample for speed, then on everything for the best
            sample = list(img)[:400]
            sc = edges_between(sample, current) / len(sample)
            if best is None or sc > best[0]:
                best = (sc, wi, img)
        if best is None:
            break
        sc, wi, img = best
        wf = udg.to_float(U[wi:wi + 1])[0]
        print(f"copy {k + 1}: rotation by {math.degrees(math.atan2(wf[1], wf[0])):.3f} deg, "
              f"{len(img)} new points, about {sc:.2f} new edges per new point", flush=True)
        current |= img
        chosen.append(wi)
    udg.save_points(a.out, np.array(sorted(current), dtype=np.int64))
    print(f"wrote {len(current)} points to {a.out}; centre {cx!r} {cy!r}", flush=True)


if __name__ == "__main__":
    main()
