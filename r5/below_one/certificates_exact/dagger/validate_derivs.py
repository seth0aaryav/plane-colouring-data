"""
validate_derivs.py -- checks the hand-derived derivative formulas used by cert_local.py (NOT part of the proof).
At random rational points (R, t, u), the fxiv enclosures of f+_x, f+_t, g2'(t), K'(t) (dg.py) are compared
with central finite differences of the defining functions, computed with mpmath at 50 digits.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import random
from fractions import Fraction
import mpmath as mp
from fxiv import Iv, ONE
import dg
from dg import fp_x, fp_t, g2_prime, K_prime, cs_u, rp_iv

mp.mp.dps = 50
random.seed(11)


def m_rp(R):
    return (1 + mp.sqrt(4 * R * R - 3)) / 2


def m_fplus(x, t, R):
    r = m_rp(R)
    n = mp.sqrt(1 + t * t - 2 * t * mp.cos(x))
    return mp.acos((r * r + n * n - 1) / (2 * r * n)) + mp.atan2(mp.sin(x), mp.cos(x) - t)


def m_delta(t, R):
    return mp.pi / 3 - mp.acos((t * t + 1 - R * R) / (2 * t))


def m_K(t, R):
    r = m_rp(R)
    d = m_delta(t, R)
    s = 1 - t
    return (2 * mp.asin(1 / (2 * r)) - mp.acos((r * r + s * s - 1) / (2 * r * s))
            - mp.atan2(mp.sin(d), mp.cos(d) - t))


def inside(iv, v, tol=mp.mpf('1e-14')):
    return mp.mpf(iv.lo) / ONE - tol <= v <= mp.mpf(iv.hi) / ONE + tol


h = mp.mpf('1e-20')
bad = 0
n = 0
Rs = mp.sqrt(mp.mpf(4) / 3 - 1 / mp.sqrt(3))
for k in range(400):
    R = Fraction(int((Rs + mp.mpf('1e-3') * random.random()) * 10 ** 15), 10 ** 15)
    mR = mp.mpf(R.numerator) / R.denominator
    rI = rp_iv(Iv.q(R))
    # f+_x, f+_t near corner 2 and in the bulk
    t = Fraction(random.randint(130000, 410000), 10 ** 6)
    u = Fraction(random.randint(0, 268000), 10 ** 6)
    mt = mp.mpf(t.numerator) / t.denominator
    mx = 2 * mp.atan(mp.mpf(u.numerator) / u.denominator)
    cx, sx = cs_u(Iv.q(u))
    fx_iv = fp_x(cx, sx, Iv.q(t), rI)
    ft_iv = fp_t(cx, sx, Iv.q(t), rI)
    fx_m = (m_fplus(mx + h, mt, mR) - m_fplus(mx - h, mt, mR)) / (2 * h)
    ft_m = (m_fplus(mx, mt + h, mR) - m_fplus(mx, mt - h, mR)) / (2 * h)
    n += 2
    bad += (not inside(fx_iv, fx_m)) + (not inside(ft_iv, ft_m))
    # g2'(t) on [t_c, t_c + 0.03]
    tc = (mp.sqrt(3) - mp.sqrt(4 * mR * mR - 1)) / 2
    t2 = Fraction(int((tc + mp.mpf('0.03') * random.random()) * 10 ** 12), 10 ** 12)
    mt2 = mp.mpf(t2.numerator) / t2.denominator
    g_iv = g2_prime(Iv.q(t2), Iv.q(R), rI)
    gg = lambda tt: m_fplus(m_delta(tt, mR), tt, mR)
    g_m = (gg(mt2 + h) - gg(mt2 - h)) / (2 * h)
    # K'(t) on [r_- - 0.1, r_-]
    rm = 1 - m_rp(mR)
    t3 = Fraction(int((rm - mp.mpf('0.1') * random.random()) * 10 ** 12), 10 ** 12)
    mt3 = mp.mpf(t3.numerator) / t3.denominator
    K_iv = K_prime(Iv.q(t3), Iv.q(R), rI)
    K_m = (m_K(mt3 + h, mR) - m_K(mt3 - h, mR)) / (2 * h)
    n += 2
    bad += (not inside(g_iv, g_m)) + (not inside(K_iv, K_m))
    if k < 2:
        print('sample: f+_x %s vs %s | g2\' %s vs %s | K\' %s vs %s' % (fx_iv, mp.nstr(fx_m, 17), g_iv, mp.nstr(g_m, 17),
                                                                       K_iv, mp.nstr(K_m, 17)))
print('derivative formulas: %d interval enclosures checked against 50-digit finite differences, FAILED = %d' % (n, bad))
