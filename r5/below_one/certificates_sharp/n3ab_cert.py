"""
n3ab_cert.py -- C2 certificate of N3(a,b) away from the centred triangle, uniformly in
R in (R_T, R_up], R_up = 0.9416468.

Statement (I5): for every unit triangle in standard orientation with centre g in
[-9/16, 9/16]^2 minus (-1/16, 1/16)^2 whose vertices satisfy |p_j| <= R_up and some
r_-(R_up) < |p_j| < r_+(R_up), there is a dyadic rho with 1/2 < rho < R* such that the
circle |x| = rho has a cut-free open arc longer than c(rho) = 2 asin(1/(2 rho)).
(rho < R* < r_+(R) and rho > 1/2 > r_-(R) for every R > R_T, so the circle lies in A_R.)

Box exclusion (all configurations in the box are outside the superset):
  OUT     some vertex has |p_j|^2 > R_up^2 on the whole box;
  CENTRAL some vertex has |p_j| <= r_-(R_up) on the whole box (then the other two have
          |p| >= 1 - r_-(R_up) = r_+(R_up), so no vertex lies in the open annulus);
  NOA     every vertex has |p_j| <= r_- or |p_j| >= r_+ on the whole box.
Boxes inside the closed square [-1/16,1/16]^2 are covered by local_cert.py.
Why [-9/16,9/16]^2 suffices: a valid triangle has |g| < 0.51, since the vertex within 60 deg
of g has |p|^2 >= |g|^2 + |g|/sqrt3 + 1/3 > R_up^2 when |g| >= 0.51 (checked below).
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
from fractions import Fraction
import numpy as np
from fxiv import Iv, ONE, best_certified_gap
from geom import (RUP2, RM_UP2, RP_UP2, SQ3, fRSTAR, fOFF, tri_vertices, norm2, arg_box,
                  cuts_for_point, chord_hi, rho_below_rstar, f_margins, f_arc_ok, fRUP, fRM_UP, fRP_UP)

VALIDATE = '--validate' in sys.argv      # float re-check of every witness at random points
NO_SKIP = '--no-skip' in sys.argv        # negative control: do not hand the centre to the local lemma
rng = np.random.default_rng(2026)
val_pts = 0
val_bad = 0

t_start = time.time()
T0 = Fraction(1, 16)
LIM = Fraction(9, 16)
STEP = Fraction(1, 32)
MAXDEPTH = 9

# |g| >= 0.51  =>  |g|^2 + |g|/sqrt3 + 1/3 > R_up^2   (lower bound, increasing in |g|)
gb = Iv.q(Fraction(51, 100))
chk = gb.sqr() + gb / SQ3 + Fraction(1, 3)
assert chk.lo > RUP2.hi, 'domain bound check failed'
print('domain bound: |g|=0.51 gives |p|^2 >= %.6f > R_up^2 = %.6f' % (chk.lo / ONE, RUP2.hi / ONE))

RHO_GRID = np.unique(np.concatenate([np.linspace(0.52, fRSTAR - 1e-7, 240),
                                     fRSTAR - np.logspace(-7, -1.5, 30)]))
RHO_GRID = RHO_GRID[RHO_GRID < fRSTAR - 5e-8]

stats = dict(ok=0, OUT=0, CENTRAL=0, NOA=0, skipped_local=0, split=0)
FAILED = []
min_margin = None
min_margin_box = None
rho_used = []


def classify(n2):
    if any(q.lo > RUP2.hi for q in n2):
        return 'OUT'
    if any(q.hi <= RM_UP2.lo for q in n2):
        return 'CENTRAL'
    if all(q.hi <= RM_UP2.lo or q.lo >= RP_UP2.hi for q in n2):
        return 'NOA'
    return None


def try_box(x0, x1, y0, y1):
    """returns ('excl', kind) / ('ok', margin_rad, rho) / ('fail', None, None)"""
    GX = Iv.q(x0).hull(Iv.q(x1))
    GY = Iv.q(y0).hull(Iv.q(y1))
    P = tri_vertices(GX, GY)
    n2 = [norm2(p) for p in P]
    kind = classify(n2)
    if kind:
        return ('excl', kind, None)
    gc = np.array([float(x0 + x1) / 2, float(y0 + y1) / 2])
    Pc = gc[None, :] + fOFF
    m = f_margins(np.arctan2(Pc[:, 1], Pc[:, 0]), np.hypot(Pc[:, 0], Pc[:, 1]), RHO_GRID)
    order = np.argsort(-m)[:3]
    try:
        thetas = [arg_box(p[0], p[1]) for p in P]
        ss = [q.sqrt() for q in n2]
    except (ValueError, ZeroDivisionError):
        return ('fail', None, None)
    for k in order:
        rho = rho_below_rstar(RHO_GRID[k])
        try:
            cuts = []
            for j in range(3):
                cuts += cuts_for_point(thetas[j], ss[j], rho)
        except (AssertionError, ValueError, ZeroDivisionError):
            continue
        res = best_certified_gap(cuts, chord_hi(rho))
        if res is not None:
            if VALIDATE:
                validate(x0, x1, y0, y1, rho.lo / ONE, res[1] / ONE, res[2] / ONE)
            return ('ok', res[0] / ONE, rho.lo / ONE)
    return ('fail', None, None)


def validate(x0, x1, y0, y1, rho, a, b, k=12):
    """sample triangles in the box (corners + random; the certificate covers the whole box) and
    re-check the certified arc (a,b) at rho in float."""
    global val_pts, val_bad
    xs = [float(x0), float(x1)] + list(rng.uniform(float(x0), float(x1), k))
    ys = [float(y0), float(y1)] + list(rng.uniform(float(y0), float(y1), k))
    pts = [(xs[0], ys[0]), (xs[0], ys[1]), (xs[1], ys[0]), (xs[1], ys[1])] + list(zip(xs[2:], ys[2:]))
    for gx, gy in pts:
        P = np.array([gx, gy])[None, :] + fOFF
        s = np.hypot(P[:, 0], P[:, 1])
        th = np.arctan2(P[:, 1], P[:, 0])
        val_pts += 1
        ok, _ = f_arc_ok(th, s, rho, a, b)
        if not ok:
            val_bad += 1


def rec(x0, x1, y0, y1, depth):
    global min_margin, min_margin_box
    if (not NO_SKIP) and -T0 <= x0 and x1 <= T0 and -T0 <= y0 and y1 <= T0:
        stats['skipped_local'] += 1
        return
    r = try_box(x0, x1, y0, y1)
    if r[0] == 'excl':
        stats[r[1]] += 1
        return
    if r[0] == 'ok':
        stats['ok'] += 1
        rho_used.append(r[2])
        if min_margin is None or r[1] < min_margin:
            min_margin = r[1]
            min_margin_box = (float(x0), float(x1), float(y0), float(y1), r[2])
        return
    if depth >= MAXDEPTH:
        FAILED.append((float(x0), float(x1), float(y0), float(y1)))
        return
    stats['split'] += 1
    xm = (x0 + x1) / 2
    ym = (y0 + y1) / 2
    for (a, b) in ((x0, xm), (xm, x1)):
        for (c, d) in ((y0, ym), (ym, y1)):
            rec(a, b, c, d, depth + 1)


n = int(2 * LIM / STEP)
for kx in range(n):
    for ky in range(n):
        rec(-LIM + kx * STEP, -LIM + (kx + 1) * STEP, -LIM + ky * STEP, -LIM + (ky + 1) * STEP, 0)

print('N3(a,b) uniform, away from centre:  certified boxes %d, excluded OUT %d CENTRAL %d NOA %d, '
      'inside local square %d, splits %d' % (stats['ok'], stats['OUT'], stats['CENTRAL'], stats['NOA'],
                                            stats['skipped_local'], stats['split']))
print('smallest certified margin %.4f deg at box %s' % (np.degrees(min_margin), min_margin_box))
ru = np.array(rho_used)
print('test radii used: min %.6f max %.10f (R* = %.10f)' % (ru.min(), ru.max(), fRSTAR))
if VALIDATE:
    print('validation: %d sampled configurations re-checked in float, %d violations' % (val_pts, val_bad))
if NO_SKIP:
    print('NEGATIVE CONTROL (--no-skip): failures are expected near g = 0')
print('FAILED = %d   time %.1fs' % (len(FAILED), time.time() - t_start))
for fb in FAILED[:20]:
    print('  failed box', fb)
