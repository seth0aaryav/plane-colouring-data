"""
cert_bulk.py -- (C) for R in [R* + delta, R_T]: direct box subdivision, no derivatives.

Claim certified (each slab R in [Rlo, Rhi]):  for every R in the slab, every t in [1-R, r_-(R)],
every x in [0, mu(t)]:   Hhat(R, t, x) = 2pi - c(r+) - 2[gamma(n, r+) + theta] > 0.
(x < 0 is not needed: f+(-x) = gamma(n(x)) - theta(x) <= f+(x).)

Box test: superset t in [1-Rhi, 1-r+(Rlo)], u = tan(x/2) in [0, U_MAX];
  - discard a box if x_lo > (upper bound of mu over the box and slab)       [outside the domain];
  - else certify if 2pi - c(r_lo) - 2[gamma(n(t_hi,u_lo), r_lo) + theta(u_hi,t_hi)] > 0   [(M1)-(M4)].
Slabs are geometric in R - R* (ratio 5/4); a slab with a failed box is bisected (up to 6 times).

Options:  --validate        re-check every certified box at random float points (not part of the proof)
          --delta 1/1000    (Fraction) lower end R* + delta
          --Rrange a b      NEGATIVE CONTROL: run on [R* + a, R* + b] (a, b Fractions; may be negative)
          --no-window       NEGATIVE CONTROL: replace mu(t) by lambda(t)/2 (drop Lemma W)
          --demand d        NEGATIVE CONTROL: require Hhat > F2(R_lo) + d degrees instead of > 0
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
import random
import math
from fractions import Fraction
from fxiv import Iv, ONE, F, PI, TWO_PI, acos_lower_at, acos_upper_at
import dg
from dg import (Slab, RSTAR, RT, U_MAX, to_fx_ceil, to_fx_floor, fx, hhat_lo, fplus_hi, x_lo_of, quadtree)

args = sys.argv[1:]
VALIDATE = '--validate' in args
NOWIN = '--no-window' in args
DELTA = Fraction(1, 1000)
if '--delta' in args:
    DELTA = Fraction(args[args.index('--delta') + 1])
DEMAND = None
if '--demand' in args:
    DEMAND = Fraction(args[args.index('--demand') + 1])
RRANGE = None
if '--Rrange' in args:
    i = args.index('--Rrange')
    RRANGE = (Fraction(args[i + 1]), Fraction(args[i + 2]))

U_MAX_I = to_fx_ceil(U_MAX)
t_start = time.time()


def mu_hi_nowin(t_lo, t_hi, R):
    """NEGATIVE CONTROL: visible arc only (no window): upper bound of lambda/2."""
    t = Iv(t_lo, t_hi)
    h = (t.sqr() + 1 - R.sqr()) / (t * 2)
    return acos_upper_at(h.lo)


def make_test(slab, need):
    def test(b):
        t0, t1, u0, u1 = b
        if NOWIN:
            if x_lo_of(u0) > mu_hi_nowin(t0, t1, slab.R):
                return ('out',)
            try:
                fp, th = fplus_hi(t1, u0, u1, slab.rlo)
            except ValueError:
                return ('fail',)
            m = TWO_PI.lo - slab.c_hi - 2 * fp
        else:
            res = hhat_lo(slab, t0, t1, u0, u1)
            if res is None:
                return ('out',)
            m = res[0]
        if m > need:
            return ('ok', m)
        return ('fail',)
    return test


def run_slab(Rlo, Rhi, depth=0):
    slab = Slab(Rlo, Rhi)
    need = 0
    if DEMAND is not None:          # NEGATIVE CONTROL: Hhat > F2(R_lo) + DEMAND deg (F2 via float, display-grade)
        need = to_fx_floor(Fraction(dg.F2_f(fx(Rlo))) + DEMAND * Fraction(314159265358979, 18000000000000000))
    nt, nu = 32, 8
    T0, T1 = slab.tmin, slab.tmax
    boxes = []
    for i in range(nt):
        for j in range(nu):
            boxes.append((T0 + (T1 - T0) * i // nt, T0 + (T1 - T0) * (i + 1) // nt,
                          U_MAX_I * j // nu, U_MAX_I * (j + 1) // nu))
    neg = DEMAND is not None or NOWIN or RRANGE is not None
    st = quadtree(boxes, make_test(slab, need), max_depth=(6 if neg else 22), max_fail=(50 if neg else None))
    if st['FAILED'] and depth < 6 and DEMAND is None and not NOWIN and RRANGE is None:
        Rm = (Rlo + Rhi) // 2
        a = run_slab(Rlo, Rm, depth + 1)
        b = run_slab(Rm, Rhi, depth + 1)
        return a + b
    return [(slab, st)]


def validate(slab, st, rng, per_box=3):
    """float re-check of certified boxes (not part of the proof)."""
    bad = 0
    n = 0
    for (b, m) in st['certified']:
        t0, t1, u0, u1 = (fx(v) for v in b)
        for _ in range(per_box):
            R = fx(slab.Rlo) + (fx(slab.Rhi) - fx(slab.Rlo)) * rng.random()
            t = t0 + (t1 - t0) * rng.random()
            u = u0 + (u1 - u0) * rng.random()
            x = 2 * math.atan(u)
            r = dg.rp_f(R)
            if not (1 - R <= t <= 1 - r):
                continue
            if x > (dg.mu_f(t, R) if not NOWIN else math.acos(min(1, dg.h_f(t, R)))):
                continue
            n += 1
            if dg.hhat_f(R, t, x) < fx(m) - 1e-12:
                bad += 1
    return bad, n


if __name__ == '__main__':
    if RRANGE is not None:
        lo = RSTAR.lo + to_fx_floor(RRANGE[0])
        hi = RSTAR.hi + to_fx_ceil(RRANGE[1])
        edges = [lo, hi]
    else:
        S = RSTAR.lo + to_fx_floor(DELTA)
        edges = [S]
        d = DELTA
        while edges[-1] < RT.hi:
            d = d * Fraction(5, 4)
            edges.append(min(RSTAR.lo + to_fx_floor(d), RT.hi))
        edges[-1] = RT.hi
    print('bulk (C): R from %.10f to %.10f  (R* = %.10f, R_T = %.10f), %d slabs%s%s%s' % (
        fx(edges[0]), fx(edges[-1]), RSTAR.f(), RT.f(), len(edges) - 1,
        '  [NEGATIVE CONTROL --no-window]' if NOWIN else '',
        '  [NEGATIVE CONTROL --demand %s deg above F2(R_lo)]' % DEMAND if DEMAND is not None else '',
        '  [NEGATIVE CONTROL --Rrange]' if RRANGE is not None else ''))
    results = []
    for k in range(len(edges) - 1):
        results += run_slab(edges[k], edges[k + 1])
    tot = {'ok': 0, 'out': 0, 'split': 0, 'FAILED': 0}
    worst = None
    rng = random.Random(2026)
    vbad = vn = 0
    for slab, st in results:
        for key in tot:
            tot[key] += st[key]
        mm = st['min_margin']
        if mm is not None and (worst is None or mm < worst[0]):
            worst = (mm, slab, st['argmin'])
        F2lo = dg.F2_f(fx(slab.Rlo)) * 180 / math.pi
        print('  %s  boxes ok %6d out %6d split %6d FAILED %d   min certified Hhat %9.4f deg  (float F2(R_lo) = %9.4f deg)' % (
            slab, st['ok'], st['out'], st['split'], st['FAILED'],
            float('nan') if mm is None else fx(mm) * 180 / math.pi, F2lo))
        if st['FAILED']:
            for b in st['failed_boxes'][:3]:
                print('      failed box t in [%.6f, %.6f], u in [%.6f, %.6f]' % tuple(fx(v) for v in b))
        if VALIDATE:
            b_, n_ = validate(slab, st, rng)
            vbad += b_
            vn += n_
    print('total: certified boxes %d, excluded (outside domain) %d, splits %d, FAILED %d' % (
        tot['ok'], tot['out'], tot['split'], tot['FAILED']))
    if worst:
        print('smallest certified margin %.5f deg in %s at t in [%.6f,%.6f], u in [%.6f,%.6f]' % (
            fx(worst[0]) * 180 / math.pi, worst[1], *(fx(v) for v in worst[2])))
    if VALIDATE:
        print('validation (float, not part of the proof): %d sampled points in certified boxes, %d violations' % (vn, vbad))
    if NOWIN or DEMAND is not None or RRANGE is not None:
        print('NEGATIVE CONTROL: failures are expected')
    print('FAILED = %d   time %.1fs' % (tot['FAILED'], time.time() - t_start))
