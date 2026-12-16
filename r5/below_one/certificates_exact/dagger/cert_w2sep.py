"""
cert_w2sep.py -- (B) Lemma W2 and the separation bounds, for every R in [R*, R_T].

(B)  W2: a strong point w in the rim zone (t = |w| in [r+, R)) has no windowed unit neighbour in the
     closed rim zone.  The windowed neighbours are w + e(a) (a measured from -w^), |a| <= delta(t), and
     |w + e(a)|^2 = 1 + t^2 - 2t cos a is largest at |a| = delta(t), where it equals
         Q(t) = (1 + t^2 + R^2)/2 - sqrt3 * sqrt(t^2 - ((t^2 + 1 - R^2)/2)^2).
     Certified: Q(t) < r_+^2 for all t in [r_+, R].

(S1) case-C separation: theta(x;t) <= THETA for t in [1-R, r_-], 0 <= x <= mu(t)  (quadtree with the
     same domain test as cert_bulk.py).  Then two compatible rim points with a common crossing in D_R are
     at most 2*THETA apart (seen from 0).
(S2) nested separation: psi(r_+) - c(R) < 16 deg, where psi(s) = acos((R^2+s^2-1)/(2Rs)) is the half-cap
     of C_p on |x| = R (psi decreasing in s, psi(R) = c(R)).  Nested pairs are at most psi(r+) - psi(R) apart.
(S3) the crude constants of the analytic case-N lemma: c(R_T) > 64 deg (so psi >= c(R) > 64 deg and
     psi_1 + psi_2 > 128 deg > 90 deg) and R^2 + r_-^2 < 1 on [R*, R_T].

Options: --theta d (degrees, default 35.5);  NEGATIVE CONTROLS: --w2-bound rm (demand Q < r_-(R)^2 - 1e-3,
         false: Q(r+) = r_-^2), --theta 35 (false: sup theta = c(R*)/2 = 35.104 deg).
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
import math
from fractions import Fraction
from fxiv import Iv, ONE, F, PI, atan, acos, acos_upper_at, acos_lower_at
import dg
from dg import (Slab, RSTAR, RT, SQ3, DEG, U_MAX, to_fx_ceil, to_fx_floor, fx, cs_u, x_lo_of, mu_hi,
                quadtree, c_iv, rp_iv)

args = sys.argv[1:]
THETA = Fraction(args[args.index('--theta') + 1]) if '--theta' in args else Fraction(71, 2)
W2NEG = '--w2-bound' in args
NEG = W2NEG or THETA != Fraction(71, 2)
U_MAX_I = to_fx_ceil(U_MAX)
t_start = time.time()
FAILED = 0
deg = 180 / math.pi


def Q_iv(t, R):
    a = (t.sqr() + 1 - R.sqr()) * Fraction(1, 2)
    return (1 + t.sqr() + R.sqr()) * Fraction(1, 2) - SQ3 * (t.sqr() - a.sqr()).sqrt()


def theta_hi(t_hi, u_hi):
    t = Iv.raw(t_hi)
    cx, sx = cs_u(Iv.raw(u_hi))
    X = cx - t
    assert X.lo > 0
    return atan(sx / X).hi


if __name__ == '__main__':
    NS = 24
    edges = [RSTAR.lo + (RT.hi - RSTAR.lo) * k // NS for k in range(NS + 1)]
    # ---------------- (B) W2
    worst = None
    nb = 0
    for k in range(NS):
        slab = Slab(edges[k], edges[k + 1])
        bound = Iv.raw(slab.rlo).sqr().lo                       # r+^2 >= rlo^2
        if W2NEG:                                                # NEGATIVE CONTROL: r_-^2 - 1e-3 (upper end)
            bound = (Iv.raw(ONE - slab.rlo).sqr() - Fraction(1, 1000)).hi
        a, b = slab.rlo, slab.Rhi                                # t in [r+, R] subset [rlo, Rhi]
        stack = [(a + (b - a) * i // 32, a + (b - a) * (i + 1) // 32, 0) for i in range(32)]
        while stack:
            t0, t1, d = stack.pop()
            q = Q_iv(Iv(t0, t1), slab.R)
            if q.hi < bound:
                nb += 1
                m = bound - q.hi
                worst = m if worst is None else min(worst, m)
            elif d < 10:
                tm = (t0 + t1) // 2
                stack += [(t0, tm, d + 1), (tm, t1, d + 1)]
            else:
                FAILED += 1
    print('(B) W2: Q(t) < r+^2 on t in [r+, R], R in [R*, R_T] (%d slabs): %d pieces, smallest margin r+^2 - Q >= %.5f%s'
          % (NS, nb, fx(worst) if worst is not None else float('nan'), '   [NEGATIVE CONTROL: bound r_-^2 - 1e-3]' if W2NEG else ''))
    print('    float: max Q over t is at t = r+ where Q = r_-^2 (e.g. R*: r_- = %.6f vs r+ = %.6f)' % (1 - 1 / math.sqrt(3), 1 / math.sqrt(3)))
    # ---------------- (S1) case-C separation
    TH = (DEG * THETA).lo
    tot = {'ok': 0, 'out': 0, 'split': 0, 'FAILED': 0}
    thmax = 0
    for k in range(NS):
        slab = Slab(edges[k], edges[k + 1])

        def test(b, slab=slab):
            t0, t1, u0, u1 = b
            if x_lo_of(u0) > mu_hi(t0, t1, slab.R):
                return ('out',)
            th = theta_hi(t1, u1)
            if th < TH:
                return ('ok', th)
            return ('fail',)
        boxes = [(slab.tmin + (slab.tmax - slab.tmin) * i // 32, slab.tmin + (slab.tmax - slab.tmin) * (i + 1) // 32,
                  U_MAX_I * j // 8, U_MAX_I * (j + 1) // 8) for i in range(32) for j in range(8)]
        st = quadtree(boxes, test, max_depth=(6 if NEG else 14), max_fail=(50 if NEG else None))
        for key in tot:
            tot[key] += st[key]
        thmax = max([thmax] + [m for (_, m) in st['certified']])
    FAILED += tot['FAILED']
    print('(S1) theta <= %s deg on the case-C domain: certified %d, excluded %d, splits %d, FAILED %d (largest certified upper bound %.4f deg)'
          % (THETA, tot['ok'], tot['out'], tot['split'], tot['FAILED'], fx(thmax) * deg))
    print('     => compatible pairs with a common crossing in D_R are at most %s deg apart (float sup: c(R) <= c(R*) = %.4f deg)'
          % (2 * THETA, dg.c_f(dg.fRSTAR) * deg))
    # ---------------- (S2) nested separation (finer slabs; only < 26 deg is needed by the proof)
    worst = None
    NS2 = 192
    edges2 = [RSTAR.lo + (RT.hi - RSTAR.lo) * k // NS2 for k in range(NS2 + 1)]
    for k in range(NS2):
        slab = Slab(edges2[k], edges2[k + 1])
        R = slab.R
        s = slab.r
        cpsi = (R.sqr() + s.sqr() - 1) / ((R * s) * 2)
        psi_hi = acos_upper_at(cpsi.lo)
        cR_lo = c_iv(Iv.raw(slab.Rhi)).lo                        # c decreasing
        diff = psi_hi - cR_lo
        worst = diff if worst is None else max(worst, diff)
    ok2 = worst < (DEG * 16).lo
    if not ok2:
        FAILED += 1
    print('(S2) nested pairs: psi(r+) - c(R) <= %.4f deg < 16 deg: %s   (float: %.3f deg at R*, %.3f deg at R_T)' % (
        fx(worst) * deg, ok2,
        (math.acos((2 / math.sqrt(3) - 1) / (2 * dg.fRSTAR)) - dg.c_f(dg.fRSTAR)) * deg,
        (math.acos((dg.fRSTAR ** 2 + dg.fRT ** 2 - 1) / (2 * dg.fRSTAR * dg.fRT)) - dg.c_f(dg.fRT)) * deg))
    # ---------------- (S3) constants of the case-N lemma
    cRT = c_iv(RT)
    ok3 = cRT.lo > (DEG * 64).hi
    worst = None
    for k in range(NS):
        slab = Slab(edges[k], edges[k + 1])
        v = slab.R.sqr() + (1 - slab.r).sqr()
        worst = v.hi if worst is None else max(worst, v.hi)
    ok4 = worst < ONE
    if not (ok3 and ok4):
        FAILED += 1
    print('(S3) c(R_T) = [%.5f, %.5f] deg > 64 deg: %s;  max (R^2 + r_-^2) <= %.5f < 1: %s' % (
        fx(cRT.lo) * deg, fx(cRT.hi) * deg, ok3, fx(worst), ok4))
    if NEG:
        print('NEGATIVE CONTROL: failures are expected')
    print('FAILED = %d   time %.1fs' % (FAILED, time.time() - t_start))
