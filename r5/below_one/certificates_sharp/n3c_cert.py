"""
n3c_cert.py -- C2 certificate of N3(c) (three rim points), uniformly in R in (R_T, R_up].

Statement (I4): for all q_k = t_k (cos f_k, sin f_k), k=1,2,3, with t_k in [R*, R_up] and
any angles, some dyadic rho in (1/2, R*) gives a cut-free open arc of |x| = rho longer than
c(rho).  Cuts of q_k: f_k +- gamma(t_k, rho).
Reduction: rotate so f_1 = 0, relabel so 0 <= f_2 <= f_3 <= 2pi (radii move with labels;
each radius ranges over the same interval).  Coincident points are allowed, so this also
covers two points (families (1,1)) and one point.
Angles are parametrised in turns: f = 2pi u, boxes in u have rational endpoints.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
from fractions import Fraction
import numpy as np
from fxiv import Iv, ONE, F, TWO_PI, best_certified_gap
from geom import (RSTAR, RUP, fRSTAR, gamma_range, chord_hi, rho_below_rstar, f_margins, f_arc_ok)

VALIDATE = '--validate' in sys.argv
rng = np.random.default_rng(7)
val_pts = 0
val_bad = 0
t_start = time.time()
NU = 36
MAXBOX = 2_000_000
T_LO = RSTAR.lo          # dyadic <= R*
T_HI = RUP.hi            # dyadic >= R_up
RHO_MAX = fRSTAR         # test radii must be < R*
NEG = None
if '--R' in sys.argv:    # NEGATIVE CONTROL: rim range [r+(R), R], test radii < r+(R), at a smaller R
    NEG = Fraction(sys.argv[sys.argv.index('--R') + 1])
    RN = Iv.q(NEG)
    rp = (1 + (4 * RN.sqr() - 3).sqrt()) * Fraction(1, 2)
    T_LO, T_HI = rp.lo, RN.hi
    RHO_MAX = rp.lo / ONE
    MAXBOX = 60000

RHO_GRID = np.unique(np.concatenate([np.linspace(0.55, RHO_MAX - 1e-7, 160),
                                     RHO_MAX - np.logspace(-7, -1.5, 25)]))
RHO_GRID = RHO_GRID[RHO_GRID < RHO_MAX - 5e-8]


def rho_dyadic(r):
    if NEG is None:
        return rho_below_rstar(r)
    n = int(np.floor(r * 2 ** 40))
    I = Iv.q(Fraction(n, 2 ** 40))
    assert I.hi < T_LO and I.lo > (ONE >> 1)
    return I

stats = dict(ok=0, split=0, empty=0)
FAILED = []
min_margin = None
min_box = None


def fgamma(t, rho):
    return np.arccos((rho * rho + t * t - 1) / (2 * rho * t))


def try_box(box):
    """box = (u2lo,u2hi,u3lo,u3hi, (t1lo,t1hi),(t2lo,t2hi),(t3lo,t3hi)) with int t's."""
    u2lo, u2hi, u3lo, u3hi, T1, T2, T3 = box
    U = [None, Iv.q(u2lo).hull(Iv.q(u2hi)), Iv.q(u3lo).hull(Iv.q(u3hi))]
    th = [Iv.q(0), TWO_PI * U[1], TWO_PI * U[2]]
    Ts = [Iv(*T1), Iv(*T2), Iv(*T3)]
    # float witness search at the box centre
    fc = np.array([0.0, float(u2lo + u2hi) * np.pi, float(u3lo + u3hi) * np.pi])
    tc = np.array([(T.lo + T.hi) / 2 / ONE for T in Ts])
    m = f_margins(fc, tc, RHO_GRID)
    order = np.argsort(-m)[:3]
    for k in order:
        rho = rho_dyadic(RHO_GRID[k])
        cuts = []
        for j in range(3):
            g = gamma_range(Ts[j], rho)
            if g is None:
                continue
            cuts.append(th[j] - g)
            cuts.append(th[j] + g)
        res = best_certified_gap(cuts, chord_hi(rho))
        if res is not None:
            if VALIDATE:
                validate(box, rho.lo / ONE, res[1] / ONE, res[2] / ONE)
            return res[0] / ONE, RHO_GRID[k]
    return None, (fc, tc, RHO_GRID[order[0]])


def validate(box, rho, a, b, k=10):
    global val_pts, val_bad
    u2lo, u2hi, u3lo, u3hi, T1, T2, T3 = box
    for _ in range(k):
        f = np.array([0.0, 2 * np.pi * rng.uniform(float(u2lo), float(u2hi)),
                      2 * np.pi * rng.uniform(float(u3lo), float(u3hi))])
        t = np.array([rng.uniform(T[0], T[1]) / ONE for T in (T1, T2, T3)])
        val_pts += 1
        ok, _ = f_arc_ok(f, t, rho, a, b)
        if not ok:
            val_bad += 1


def split(box, info):
    """bisect the coordinate with the largest effect on cut positions."""
    u2lo, u2hi, u3lo, u3hi, T1, T2, T3 = box
    fc, tc, rho = info
    w = [2 * np.pi * float(u2hi - u2lo), 2 * np.pi * float(u3hi - u3lo)]
    for T in (T1, T2, T3):
        w.append(fgamma(T[0] / ONE, rho) - fgamma(T[1] / ONE, rho))
    k = int(np.argmax(w))
    if k == 0:
        um = (u2lo + u2hi) / 2
        return [(u2lo, um, u3lo, u3hi, T1, T2, T3), (um, u2hi, u3lo, u3hi, T1, T2, T3)]
    if k == 1:
        um = (u3lo + u3hi) / 2
        return [(u2lo, u2hi, u3lo, um, T1, T2, T3), (u2lo, u2hi, um, u3hi, T1, T2, T3)]
    Ts = [T1, T2, T3]
    T = Ts[k - 2]
    tm = (T[0] + T[1]) // 2
    out = []
    for half in ((T[0], tm), (tm, T[1])):
        nt = list(Ts)
        nt[k - 2] = half
        out.append((u2lo, u2hi, u3lo, u3hi, nt[0], nt[1], nt[2]))
    return out


stack = []
for a in range(NU):
    for b in range(a, NU):
        stack.append((Fraction(a, NU), Fraction(a + 1, NU), Fraction(b, NU), Fraction(b + 1, NU),
                      (T_LO, T_HI), (T_LO, T_HI), (T_LO, T_HI), 0))
nbox = 0
while stack:
    *box, depth = stack.pop()
    box = tuple(box)
    if box[0] > box[3]:            # u2.lo > u3.hi: no configuration with u2 <= u3
        stats['empty'] += 1
        continue
    nbox += 1
    if nbox > MAXBOX:
        print('box budget exhausted')
        FAILED.append(box)
        break
    marg, info = try_box(box)
    if marg is not None:
        stats['ok'] += 1
        if min_margin is None or marg < min_margin:
            min_margin = marg
            min_box = box
        continue
    if depth >= 40:
        FAILED.append(box)
        continue
    stats['split'] += 1
    for child in split(box, info):
        stack.append(child + (depth + 1,))

print('N3(c) uniform rim triples: certified boxes %d, splits %d, empty %d' % (stats['ok'], stats['split'], stats['empty']))
if min_box is not None:
    u2lo, u2hi, u3lo, u3hi, T1, T2, T3 = min_box
    print('smallest certified margin %.4f deg at f2 in [%.3f,%.3f] deg, f3 in [%.3f,%.3f] deg, '
          't = [%.5f,%.5f],[%.5f,%.5f],[%.5f,%.5f]'
          % (np.degrees(min_margin), 360 * float(u2lo), 360 * float(u2hi), 360 * float(u3lo), 360 * float(u3hi),
             T1[0] / ONE, T1[1] / ONE, T2[0] / ONE, T2[1] / ONE, T3[0] / ONE, T3[1] / ONE))
if VALIDATE:
    print('validation: %d sampled configurations re-checked in float, %d violations' % (val_pts, val_bad))
if NEG is not None:
    print('NEGATIVE CONTROL at R = %s (rim [%.6f, %.6f], rho < r+(R)): failures expected' % (NEG, T_LO / ONE, T_HI / ONE))
print('FAILED = %d   time %.1fs' % (len(FAILED), time.time() - t_start))
for fb in FAILED[:10]:
    print('  failed', fb)
