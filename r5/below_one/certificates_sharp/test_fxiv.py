"""Validation of fxiv against mpmath at 60 digits (NOT part of any certificate).
Checks that every enclosure produced by fxiv contains the true value."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import random
from fractions import Fraction
import mpmath as mp
from fxiv import Iv, ONE, F, PI, PI2, TWO_PI, atan, asin, acos, arg_box, atan_bounds

mp.mp.dps = 60
random.seed(12345)


def mpv(n):
    return mp.mpf(n) / mp.mpf(2) ** F


def contains(iv, x):
    return mpv(iv.lo) <= x <= mpv(iv.hi)


bad = 0
tests = 0
# pi
tests += 1
if not contains(PI, mp.pi):
    bad += 1
    print('PI fails', PI)
print('PI width (ulps):', PI.hi - PI.lo)

# atan on random points (wide dynamic range)
maxw = 0
for _ in range(4000):
    e = random.uniform(-6, 6)
    x = random.choice([-1, 1]) * 10 ** e
    X = int(mp.floor(mp.mpf(x) * 2 ** F))
    lo, hi = atan_bounds(X)
    tests += 1
    if not (mpv(lo) <= mp.atan(mpv(X)) <= mpv(hi)):
        bad += 1
        print('atan fail', x)
    maxw = max(maxw, hi - lo)
print('atan max width (ulps):', maxw)

# interval atan/asin/acos on random intervals
for _ in range(3000):
    a = random.uniform(-0.999, 0.999)
    b = a + random.uniform(0, 0.01)
    b = min(b, 0.999)
    A = Iv(int(a * ONE), int(b * ONE))
    xs = [mpv(A.lo), mpv(A.hi), mpv(A.lo) + (mpv(A.hi) - mpv(A.lo)) * mp.mpf(random.random())]
    for fn, mfn in ((asin, mp.asin), (acos, mp.acos), (atan, mp.atan)):
        R = fn(A)
        for x in xs:
            tests += 1
            if not contains(R, mfn(x)):
                bad += 1
                print('fail', fn.__name__, a, b)

# arithmetic
for _ in range(3000):
    vals = [Fraction(random.randint(-10 ** 9, 10 ** 9), random.randint(1, 10 ** 9)) for _ in range(4)]
    A = Iv.q(min(vals[0], vals[1])).hull(Iv.q(max(vals[0], vals[1])))
    B = Iv.q(min(vals[2], vals[3])).hull(Iv.q(max(vals[2], vals[3])))
    x = mp.mpf(vals[0].numerator) / vals[0].denominator
    y = mp.mpf(vals[2].numerator) / vals[2].denominator
    for R, v in ((A + B, x + y), (A - B, x - y), (A * B, x * y), (A.sqr(), x * x)):
        tests += 1
        if not contains(R, v):
            bad += 1
            print('arith fail')
    if not (B.lo <= 0 <= B.hi):
        tests += 1
        if not contains(A / B, x / y):
            bad += 1
            print('div fail')
    if A.lo >= 0:
        tests += 1
        if not contains(A.sqrt(), mp.sqrt(x)):
            bad += 1
            print('sqrt fail')

# arg_box
for _ in range(3000):
    cx = random.uniform(-1, 1)
    cy = random.uniform(-1, 1)
    w = random.uniform(0, 0.05)
    X = Iv(int((cx - w) * ONE), int((cx + w) * ONE))
    Y = Iv(int((cy - w) * ONE), int((cy + w) * ONE))
    try:
        Rg = arg_box(X, Y)
    except ValueError:
        continue
    for _k in range(3):
        px = mpv(X.lo) + (mpv(X.hi) - mpv(X.lo)) * mp.mpf(random.random())
        py = mpv(Y.lo) + (mpv(Y.hi) - mpv(Y.lo)) * mp.mpf(random.random())
        t = mp.atan2(py, px)
        ok = any(contains(Rg, t + 2 * mp.pi * m) for m in (-1, 0, 1))
        tests += 1
        if not ok:
            bad += 1
            print('arg fail', cx, cy, w, Rg)
print('tests:', tests, 'FAILED:', bad)
