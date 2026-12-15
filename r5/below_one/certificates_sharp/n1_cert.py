"""
n1_cert.py -- C2 certificate of N1, uniformly in R in (R_T, R_up].

(I1) For every unit triangle (standard orientation, centre g) with all |p_j| <= R_up and some
     r_-(R_up) < |p_j| < r_+(R_up), and every q with R* <= |q| <= R_up, some j has
         |x_in(p_j,q)|^2 = 1 + p_j.q - |p_j x q| sqrt(4/|p_j-q|^2 - 1) < R_T^2,
     i.e. C_{p_j} and C_q meet inside D_{R_T} subset D_R.
Domain: g in [-9/16,9/16]^2 (valid triangles have |g| < 0.51, see n3ab_cert.py),
q in Cartesian boxes of [-1,1]^2; a q-box is dropped only if it misses the closed annulus
(|q|^2 > R_up^2 on the box, or |q|^2 < R*^2 on the box).  Triangle boxes are dropped by the
same OUT / CENTRAL / NOA rules as in n3ab_cert.py.  No trigonometry is used.
Orientation: rotating a configuration (T,q) about 0 preserves everything, so T can be put
in standard orientation with q arbitrary.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
from fractions import Fraction
import numpy as np
from fxiv import Iv, ONE
from geom import RUP2, RM_UP2, RP_UP2, RSTAR2, RT2, tri_vertices, norm2, fOFF, fRT

TARGET2 = RT2
NEG = '--rad' in sys.argv            # negative control: demand the crossing inside a smaller disk
if NEG:
    TARGET2 = Iv.q(Fraction(sys.argv[sys.argv.index('--rad') + 1])).sqr()
VALIDATE = '--validate' in sys.argv
rng = np.random.default_rng(5)
val_pts = 0
val_bad = 0

t_start = time.time()
LIM = Fraction(9, 16)
GSTEP = Fraction(1, 16)
QSTEP = Fraction(1, 16)
MAXDEPTH = 10
stats = dict(ok=0, split=0, tri_excl=0, q_excl=0)
FAILED = []
min_margin = None
min_where = None


def tri_class(n2):
    if any(q.lo > RUP2.hi for q in n2):
        return 'OUT'
    if any(q.hi <= RM_UP2.lo for q in n2):
        return 'CENTRAL'
    if all(q.hi <= RM_UP2.lo or q.lo >= RP_UP2.hi for q in n2):
        return 'NOA'
    return None


def q_excluded(QX, QY):
    n2 = QX.sqr() + QY.sqr()
    return n2.lo > RUP2.hi or n2.hi < RSTAR2.lo


def xin2(P, QX, QY):
    dot = P[0] * QX + P[1] * QY
    cr = (P[0] * QY - P[1] * QX).abs()
    D2 = (QX - P[0]).sqr() + (QY - P[1]).sqr()
    return 1 + dot - cr * ((4 / D2) - 1).sqrt()


def validate(g, q, j, k=3):
    global val_pts, val_bad
    for _ in range(k):
        gg = np.array([rng.uniform(float(g[0]), float(g[1])), rng.uniform(float(g[2]), float(g[3]))])
        qq = np.array([rng.uniform(float(q[0]), float(q[1])), rng.uniform(float(q[2]), float(q[3]))])
        p = gg + fOFF[j]
        dot = p @ qq
        cr = abs(p[0] * qq[1] - p[1] * qq[0])
        D2 = ((qq - p) ** 2).sum()
        val_pts += 1
        if not (1 + dot - cr * np.sqrt(4 / D2 - 1) < (TARGET2.lo / ONE)):
            val_bad += 1


def rec(g, q, depth):
    global min_margin, min_where
    gx0, gx1, gy0, gy1 = g
    qx0, qx1, qy0, qy1 = q
    GX = Iv.q(gx0).hull(Iv.q(gx1))
    GY = Iv.q(gy0).hull(Iv.q(gy1))
    QX = Iv.q(qx0).hull(Iv.q(qx1))
    QY = Iv.q(qy0).hull(Iv.q(qy1))
    P = tri_vertices(GX, GY)
    if tri_class([norm2(p) for p in P]):
        stats['tri_excl'] += 1
        return
    if q_excluded(QX, QY):
        stats['q_excl'] += 1
        return
    best = None
    for j in range(3):
        try:
            E = xin2(P[j], QX, QY)
        except (ValueError, ZeroDivisionError):
            continue
        if E.hi < TARGET2.lo:
            m = (TARGET2.lo - E.hi) / ONE
            if best is None or m > best:
                best = m
                bestj = j
    if best is not None:
        stats['ok'] += 1
        if VALIDATE:
            validate(g, q, bestj)
        if min_margin is None or best < min_margin:
            min_margin = best
            min_where = (float(gx0), float(gx1), float(gy0), float(gy1), float(qx0), float(qx1), float(qy0), float(qy1))
        return
    if depth >= (2 if NEG else MAXDEPTH):
        FAILED.append((g, q))
        return
    stats['split'] += 1
    if (gx1 - gx0) >= (qx1 - qx0):
        xm, ym = (gx0 + gx1) / 2, (gy0 + gy1) / 2
        for a, b in ((gx0, xm), (xm, gx1)):
            for c, d in ((gy0, ym), (ym, gy1)):
                rec((a, b, c, d), q, depth + 1)
    else:
        xm, ym = (qx0 + qx1) / 2, (qy0 + qy1) / 2
        for a, b in ((qx0, xm), (xm, qx1)):
            for c, d in ((qy0, ym), (ym, qy1)):
                rec(g, (a, b, c, d), depth + 1)


# top-level boxes
gboxes = []
ng = int(2 * LIM / GSTEP)
for kx in range(ng):
    for ky in range(ng):
        gboxes.append((-LIM + kx * GSTEP, -LIM + (kx + 1) * GSTEP, -LIM + ky * GSTEP, -LIM + (ky + 1) * GSTEP))
qboxes = []
nq = int(2 / QSTEP)
for kx in range(nq):
    for ky in range(nq):
        b = (-1 + kx * QSTEP, -1 + (kx + 1) * QSTEP, -1 + ky * QSTEP, -1 + (ky + 1) * QSTEP)
        QX = Iv.q(b[0]).hull(Iv.q(b[1]))
        QY = Iv.q(b[2]).hull(Iv.q(b[3]))
        if q_excluded(QX, QY):
            stats['q_excl'] += 1
            continue
        qboxes.append(b)
# q outside [-1,1]^2 has |q| >= 1 > R_up: nothing lost.
if NEG:   # negative control: a deterministic subsample of the top-level boxes keeps it short
    gboxes = gboxes[::7]
for g in gboxes:
    GX = Iv.q(g[0]).hull(Iv.q(g[1]))
    GY = Iv.q(g[2]).hull(Iv.q(g[3]))
    if tri_class([norm2(p) for p in tri_vertices(GX, GY)]):
        stats['tri_excl'] += 1
        continue
    for q in qboxes:
        rec(g, q, 0)
print('(I1) N1 uniform: top-level g-boxes %d, q-boxes meeting the annulus %d' % (len(gboxes), len(qboxes)))
print('     certified 4D boxes %d, splits %d, excluded (triangle) %d, excluded (q) %d'
      % (stats['ok'], stats['split'], stats['tri_excl'], stats['q_excl']))
print('     smallest margin R_T^2 - |x_in|^2 >= %.4f at %s' % (min_margin, min_where))
if VALIDATE:
    print('     validation: %d sampled (T,q) re-checked in float, %d violations' % (val_pts, val_bad))
if NEG:
    print('     NEGATIVE CONTROL: crossing demanded inside D_r, r = %s; failures expected' % sys.argv[sys.argv.index('--rad') + 1])
print('FAILED = %d   time %.1fs' % (len(FAILED), time.time() - t_start))
for fb in FAILED[:10]:
    print('  failed', fb)
