"""
cert_local.py -- (C) for R in (R*, R* + delta]: local analysis at the two corners.

For each sub-slab R in [Rlo, Rhi] (Rlo <= R*  for the first one), with r = r_+(R) in [rlo, rhi]:

 (E)  exact, in Q(sqrt3):  4R*^2-3 = (2/sqrt3-1)^2,  4R*^2-1 = (2-1/sqrt3)^2 (both roots positive),
      2(2/sqrt3-1) = sqrt3 - (2-1/sqrt3).  Hence r_+(R*) = 1/sqrt3, c(1/sqrt3) = 120 deg,
      gamma(R*, 1/sqrt3) = 120 deg - c(R*)/2, so F1(R*) = F2(R*) = 0 exactly; F1, F2 are strictly
      increasing in R (monotonicity of c, gamma, r_+), hence F1(R), F2(R) > 0 for every R > R*.

 Corner neighbourhoods (fixed boxes containing the corners for every R of the sub-slab):
   N2 = {t in [Ta, Tb], x in [x_a, mu(t)]},  Ta = t_c(Rhi) - eta2, Tb = t_c(Rlo) + eta2,  x_a = 2 atan(u_a);
   N1 = {t in [T1, r_-(R)]},                 T1 = (1 - rhi) - eta1.
 (a)  f+_x > 0 on [Ta,Tb] x [u_a, U_MAX] (all r in the sub-slab)      => on N2, f+(x;t) <= f+(mu(t);t) = g(t).
 (b)  [analytic] for t <= t_c: g(t) = gamma(R,r) + theta_end(t), theta_end increasing  => g(t) <= g(t_c).
 (c)  g2'(t) = d/dt f+(delta(t);t) < 0 on [t_c(Rhi), Tb]               => g(t) <= g(t_c) for t >= t_c.
      g(t_c) = gamma(R,r) + c(R)/2, so on N2:  Hhat >= 2pi - c(r) - 2gamma(R,r) - c(R) = F2(R) > 0.
 (d)  K'(t) < 0 on [T1, 1 - rlo], K(t) = c(r) - gamma(1-t,r) - theta(delta(t);t), K(r_-) = 0
      => K >= 0 on N1, and f+(x;t) <= gamma(1-t,r) + theta(delta(t);t) = c(r) - K <= c(r) on N1,
      so Hhat >= 2pi - 3c(r) = F1(R) > 0.
 (e)  the rest of the domain: box subdivision with Hhat > 0 certified (same box test as cert_bulk.py).

Options: --validate; --delta 1/1000; --nsub 4;
  NEGATIVE CONTROLS: --bound-fx b (demand f+_x > b), --bound-g2 b (demand g2' < b), --bound-K b (demand K' < b),
                     --eta1 e (size of N1), --no-corners (box test on the whole domain, corners included).
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
import math
import random
from fractions import Fraction
from fxiv import Iv, ONE, F, PI, TWO_PI
import dg
from dg import (Slab, RSTAR, RT, SQ3, U_MAX, to_fx_ceil, to_fx_floor, fx, hhat_lo, quadtree, cs_u,
                fp_x, g2_prime, K_prime, tc_iv, rp_iv, c_iv, gamma_iv)

args = sys.argv[1:]


def opt(name, default):
    if name in args:
        return Fraction(args[args.index(name) + 1])
    return default


VALIDATE = '--validate' in args
DELTA = opt('--delta', Fraction(1, 1000))
NSUB = int(opt('--nsub', 4))
ETA2 = Fraction(3, 100)
ETA1 = opt('--eta1', Fraction(1, 10))
U_A = Fraction(227, 1024)                       # x_a = 2 atan(227/1024) = 24.997 deg
BFX = opt('--bound-fx', Fraction(0))            # certify f+_x > BFX
BG2 = opt('--bound-g2', Fraction(0))            # certify g2' < BG2
BK = opt('--bound-K', Fraction(0))              # certify K' < BK
NOCORNERS = '--no-corners' in args
NEG = any(a in args for a in ('--bound-fx', '--bound-g2', '--bound-K', '--no-corners')) or ETA1 > Fraction(3, 20)
U_MAX_I = to_fx_ceil(U_MAX)
U_A_I = to_fx_floor(U_A)
t_start = time.time()
FAILED = 0


# ------------------------------------------------------------------ (E) exact identities in Q(sqrt3)
class Q3:
    """a + b sqrt3 with a, b rational (exact)."""

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a + o.a, s.b + o.b)

    def __sub__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)

    def __eq__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return s.a == o.a and s.b == o.b

    def pos(s):
        """exact sign test a + b sqrt3 > 0."""
        a, b = s.a, s.b
        if a >= 0 and b >= 0:
            return a > 0 or b > 0
        if a <= 0 and b <= 0:
            return False
        if a > 0:                       # b < 0: a > |b| sqrt3  <=>  a^2 > 3 b^2
            return a * a > 3 * b * b
        return 3 * b * b > a * a        # a < 0 < b


def exact_checks():
    inv_s3 = Q3(0, Fraction(1, 3))                  # 1/sqrt3
    R2 = Q3(Fraction(4, 3)) - inv_s3                 # R*^2
    A = Q3(0, Fraction(2, 3)) - 1                    # 2/sqrt3 - 1
    B = Q3(2) - inv_s3                               # 2 - 1/sqrt3
    ok1 = (R2 * 4 - 3 == A * A) and A.pos()          # sqrt(4R*^2-3) = 2/sqrt3 - 1  => r+(R*) = 1/sqrt3
    ok2 = (R2 * 4 - 1 == B * B) and B.pos()          # sqrt(4R*^2-1) = 2 - 1/sqrt3
    ok3 = (A * 2 == Q3(0, 1) - B)                    # cos gamma(R*,1/sqrt3) = cos(120 - c(R*)/2)
    rp_star = (Q3(1) + A) * Fraction(1, 2)
    ok4 = rp_star == inv_s3                          # r+(R*) = 1/sqrt3
    tc_star = (Q3(0, 1) - B) * Fraction(1, 2)
    ok5 = tc_star == A                               # t_c(R*) = 2/sqrt3 - 1
    print('(E) exact in Q(sqrt3): 4R*^2-3 = (2/sqrt3-1)^2, root>0: %s;  4R*^2-1 = (2-1/sqrt3)^2, root>0: %s;' % (ok1, ok2))
    print('    2(2/sqrt3-1) = sqrt3-(2-1/sqrt3) [gamma(R*,1/sqrt3) = 120deg - c(R*)/2]: %s;  r+(R*) = 1/sqrt3: %s;  t_c(R*) = 2/sqrt3-1: %s'
          % (ok3, ok4, ok5))
    # interval sanity: F1(R*), F2(R*) enclosures contain 0
    rp = rp_iv(RSTAR)
    F1 = TWO_PI - c_iv(rp) * 3
    F2 = TWO_PI - c_iv(RSTAR) - gamma_iv(RSTAR, rp) * 2 - c_iv(rp)
    z1 = F1.lo <= 0 <= F1.hi
    z2 = F2.lo <= 0 <= F2.hi
    print('    interval enclosures: F1(R*) in [%.3e, %.3e], F2(R*) in [%.3e, %.3e] rad (contain 0: %s, %s)'
          % (fx(F1.lo), fx(F1.hi), fx(F2.lo), fx(F2.hi), z1, z2))
    return ok1 and ok2 and ok3 and ok4 and ok5 and z1 and z2


# ------------------------------------------------------------------ corner certificates
def cert_fx(slab, Ta, Tb, nt=24, nu=8):
    """(a): lower bound of f+_x over [Ta,Tb] x [u_a, U_MAX] x r-slab, on an nt x nu grid (with splitting)."""
    bad = 0
    worst = None
    stack = []
    for i in range(nt):
        for j in range(nu):
            stack.append((Ta + (Tb - Ta) * i // nt, Ta + (Tb - Ta) * (i + 1) // nt,
                          U_A_I + (U_MAX_I - U_A_I) * j // nu, U_A_I + (U_MAX_I - U_A_I) * (j + 1) // nu, 0))
    nbox = 0
    while stack:
        t0, t1, u0, u1, d = stack.pop()
        cx, sx = cs_u(Iv(u0, u1))
        v = fp_x(cx, sx, Iv(t0, t1), slab.r)
        if v.lo > Iv.q(BFX).hi:
            nbox += 1
            worst = v.lo if worst is None else min(worst, v.lo)
        elif d < 6 and not (NEG and bad > 0):
            tm, um = (t0 + t1) // 2, (u0 + u1) // 2
            stack += [(t0, tm, u0, um, d + 1), (tm, t1, u0, um, d + 1), (t0, tm, um, u1, d + 1), (tm, t1, um, u1, d + 1)]
        else:
            bad += 1
            if NEG and bad >= 50:
                bad += len(stack)
                break
    return bad, nbox, worst


def cert_1d(fun, slab, a, b, sign_hi_below, n=64):
    """certify fun(t-interval, R, r).hi < bound on [a, b] (split pieces that fail, depth <= 8)."""
    bad = 0
    worst = None
    stack = [(a + (b - a) * i // n, a + (b - a) * (i + 1) // n, 0) for i in range(n)]
    nbox = 0
    bound = Iv.q(sign_hi_below).lo
    while stack:
        t0, t1, d = stack.pop()
        v = fun(Iv(t0, t1), slab.R, slab.r)
        if v.hi < bound:
            nbox += 1
            worst = v.hi if worst is None else max(worst, v.hi)
        elif d < 8 and not (NEG and bad > 0):
            tm = (t0 + t1) // 2
            stack += [(t0, tm, d + 1), (tm, t1, d + 1)]
        else:
            bad += 1
            if NEG and bad >= 50:
                bad += len(stack)
                break
    return bad, nbox, worst


def rest_test(slab):
    def test(b):
        res = hhat_lo(slab, *b)
        if res is None:
            return ('out',)
        if res[0] > 0:
            return ('ok', res[0])
        return ('fail',)
    return test


def grid(t0, t1, u0, u1, nt, nu):
    return [(t0 + (t1 - t0) * i // nt, t0 + (t1 - t0) * (i + 1) // nt,
             u0 + (u1 - u0) * j // nu, u0 + (u1 - u0) * (j + 1) // nu) for i in range(nt) for j in range(nu)]


def validate(slab, certified, rng, regions_excl, per_box=10):
    bad = n = 0
    for (b, m) in certified:
        t0, t1, u0, u1 = (fx(v) for v in b)
        for _ in range(per_box):
            R = max(fx(slab.Rlo), dg.fRSTAR) + (fx(slab.Rhi) - max(fx(slab.Rlo), dg.fRSTAR)) * rng.random()
            t = t0 + (t1 - t0) * rng.random()
            u = u0 + (u1 - u0) * rng.random()
            x = 2 * math.atan(u)
            if not (1 - R <= t <= 1 - dg.rp_f(R)) or x > dg.mu_f(t, R):
                continue
            n += 1
            if dg.hhat_f(R, t, x) < fx(m) - 1e-12:
                bad += 1
    return bad, n


def float_corner_checks(slab, Ta, Tb, T1, rng, N=4000):
    """float check (not part of the proof) of the conclusions on N1 and N2: Hhat >= F2 on N2, >= F1 on N1."""
    bad = n = 0
    xa = 2 * math.atan(float(U_A))
    for _ in range(N):
        R = max(fx(slab.Rlo), dg.fRSTAR) + (fx(slab.Rhi) - max(fx(slab.Rlo), dg.fRSTAR)) * rng.random()
        r = dg.rp_f(R)
        if rng.random() < 0.5:
            t = fx(Ta) + (fx(Tb) - fx(Ta)) * rng.random()
            mu = dg.mu_f(t, R)
            if mu < xa:
                continue
            x = xa + (mu - xa) * rng.random() ** 0.3
            n += 1
            if dg.hhat_f(R, t, x) < dg.F2_f(R) - 1e-11:
                bad += 1
        else:
            t = fx(T1) + (1 - r - fx(T1)) * rng.random() ** 0.3
            mu = dg.mu_f(t, R)
            x = mu * rng.random()
            n += 1
            if dg.hhat_f(R, t, x) < dg.F1_f(R) - 1e-11:
                bad += 1
    return bad, n


if __name__ == '__main__':
    deg = 180 / math.pi
    ok = exact_checks()
    if not ok:
        FAILED += 1
    print('(F) F1, F2 strictly increasing in R (each term monotone; see report) and = 0 at R*  =>  F1, F2 > 0 on (R*, R_T].')
    lo = RSTAR.lo
    hi = RSTAR.lo + to_fx_ceil(DELTA)
    edges = [lo + (hi - lo) * k // NSUB for k in range(NSUB + 1)]
    print("(dagger*) of R8 sec. 3.4:  360 - c(r+) - 2 G(R; r+) > 0,  G = max f+ over 1-R <= t <= r_-, 0 <= x <= mu(t)")
    print('local analysis on R in [%.10f, %.10f] (R* = %.12f), %d sub-slabs; eta2 = %s, x_a = %.4f deg, eta1 = %s%s' % (
        fx(lo), fx(hi), RSTAR.f(), NSUB, ETA2, 2 * math.atan(float(U_A)) * deg, ETA1,
        '   [NEGATIVE CONTROL]' if NEG else ''))
    rng = random.Random(7)
    vb = vn = cb = cn = 0
    worst_rest = None
    for k in range(NSUB):
        slab = Slab(edges[k], edges[k + 1])
        tc_lo = tc_iv(Iv.raw(slab.Rhi)).lo
        tc_hi = tc_iv(Iv.raw(slab.Rlo)).hi
        Ta = max(tc_lo - to_fx_ceil(ETA2), slab.tmin)     # the domain starts at t = 1 - R >= tmin
        Tb = tc_hi + to_fx_ceil(ETA2)
        T1 = (ONE - slab.rhi) - to_fx_ceil(ETA1)
        assert slab.tmin <= Ta < tc_lo and tc_hi < Tb < T1 < slab.tmax, 'corner neighbourhoods misplaced'
        print('  %s  t_c in [%.6f, %.6f], N2: t in [%.6f, %.6f]; N1: t >= %.6f (r_- >= %.6f)' % (
            slab, fx(tc_lo), fx(tc_hi), fx(Ta), fx(Tb), fx(T1), 1 - fx(slab.rhi)))
        # (a)
        b1, n1, w1 = cert_fx(slab, Ta, Tb)
        print('    (a) f+_x > %s on N2-box: %d boxes, FAILED %d, min lower bound %.4f' % (BFX, n1, b1, fx(w1) if w1 else float('nan')))
        # (c)
        b2, n2, w2 = cert_1d(g2_prime, slab, tc_lo, Tb, BG2)
        print("    (c) g2'(t) < %s on [t_c(Rhi), Tb]: %d pieces, FAILED %d, max upper bound %.4f" % (BG2, n2, b2, fx(w2) if w2 else float('nan')))
        # (d)
        b3, n3, w3 = cert_1d(K_prime, slab, T1, slab.tmax, BK)
        print("    (d) K'(t) < %s on [T1, 1 - rlo]: %d pieces, FAILED %d, max upper bound %.4f" % (BK, n3, b3, fx(w3) if w3 else float('nan')))
        FAILED += b1 + b2 + b3
        # (e) rest
        if NOCORNERS:
            regions = grid(slab.tmin, slab.tmax, 0, U_MAX_I, 32, 8)
        else:
            regions = ((grid(slab.tmin, Ta, 0, U_MAX_I, 16, 8) if Ta > slab.tmin else []) + grid(Ta, Tb, 0, U_A_I, 8, 8)
                       + grid(Tb, T1, 0, U_MAX_I, 16, 8))
        st = quadtree(regions, rest_test(slab), max_depth=(6 if NOCORNERS else 14), max_fail=(50 if NOCORNERS else None))
        mm = st['min_margin']
        print('    (e) rest: certified %d, excluded %d, splits %d, FAILED %d, min certified Hhat %.4f deg' % (
            st['ok'], st['out'], st['split'], st['FAILED'], fx(mm) * deg if mm is not None else float('nan')))
        for b in st['failed_boxes'][:3]:
            print('        failed box t in [%.6f, %.6f], u in [%.6f, %.6f]' % tuple(fx(v) for v in b))
        FAILED += st['FAILED']
        # both corners are attained in the (dagger*) domain: (t_c, 30 deg) gives F2(R), (r_-, 0) gives F1(R).
        # F2 is increasing, so F2(R) <= F2(Rhi); if F2(Rhi) < rest margin, the minimum of the margin is min(F1, F2).
        if mm is not None and not NEG:
            rph = rp_iv(Iv.raw(slab.Rhi))
            F2hi = (TWO_PI - c_iv(Iv.raw(slab.Rhi)) - gamma_iv(Iv.raw(slab.Rhi), rph) * 2 - c_iv(rph)).hi
            print('    => for every R in this sub-slab: min of the (dagger*) margin = min(F1(R), F2(R)) exactly '
                  '(F2(Rhi) <= %.4f deg < rest margin): %s' % (fx(F2hi) * deg, F2hi < mm))
        if mm is not None and (worst_rest is None or mm < worst_rest):
            worst_rest = mm
        if VALIDATE:
            a_, b_ = validate(slab, st['certified'], rng, None)
            vb += a_
            vn += b_
            a_, b_ = float_corner_checks(slab, Ta, Tb, T1, rng)
            cb += a_
            cn += b_
    print('smallest certified Hhat outside the corner neighbourhoods: %.4f deg' % (fx(worst_rest) * deg))
    print('float F2, F1 at R*+delta: %.4f, %.4f deg (> 0 by (F); the rest margin %s F2 there)' % (
        dg.F2_f(dg.fRSTAR + float(DELTA)) * deg, dg.F1_f(dg.fRSTAR + float(DELTA)) * deg,
        '>' if fx(worst_rest) > dg.F2_f(dg.fRSTAR + float(DELTA)) else '<='))
    if VALIDATE:
        print('validation (float, not part of the proof): rest boxes %d points, %d violations; corner conclusions '
              '(Hhat >= F2 on N2, >= F1 on N1) %d points, %d violations' % (vn, vb, cn, cb))
    if NEG:
        print('NEGATIVE CONTROL: failures are expected')
    if not NEG:
        print('CONCLUSION: (dagger*) holds for every R in (R*, R* + %s]%s' % (DELTA, '' if FAILED == 0 else '  -- NOT ESTABLISHED (failures)'))
    print('FAILED = %d   time %.1fs' % (FAILED, time.time() - t_start))
