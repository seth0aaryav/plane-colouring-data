"""
dg.py -- shared rigorous primitives for the certification of (dagger) (E3 sec. 3.2).

Every certified quantity is an fxiv interval (fixed point, F = 64 fractional bits, outward
rounding, exact integer arithmetic; fxiv.py is the C2 library, copied unchanged).
Floats are used only in the *_f mirrors, for validation and witness search, never in a certificate.

Notation (all angles in radians):
  r = r_+(R) = (1 + sqrt(4R^2-3))/2,  r_- = 1 - r,  c(rho) = 2 asin(1/(2 rho)),
  gamma(s, rho) = acos((rho^2 + s^2 - 1)/(2 rho s)),
  case-C frame: crossing w = (-t, 0), neighbour p = w + e(x) (x measured from -w^ = +x axis),
      n = |p| = sqrt(1 + t^2 - 2t cos x),  theta = arg p = atan2(sin x, cos x - t),
      h(t,R) = (t^2 + 1 - R^2)/(2t) = cos(lambda(t)/2),  delta(t) = pi/3 - lambda/2  (window),
      mu(t) = min(delta(t), lambda(t)/2)  (admissible |x|),
      f+(x;t) = gamma(n, r) + theta,   Hhat = 2pi - c(r) - 2 f+   (must be > 0).
  x is parametrised by u = tan(x/2):  cos x = (1-u^2)/(1+u^2),  sin x = 2u/(1+u^2) (exact rationals).

Monotonicity facts used by the box bounds (proved in DAGGER_certification.md, sec. 3):
  (M1) cos gamma(s,rho) is increasing in s and in rho for 0 < s, rho < 1  =>  gamma decreasing in both.
  (M2) n is increasing in x on [0, pi] and decreasing in t while t < cos x.
  (M3) theta is increasing in x (theta_x = (1 - t cos x)/n^2 > 0) and in t (theta_t = sin x/n^2 >= 0).
  (M4) c is decreasing;  r_+ is increasing in R.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
from fractions import Fraction
from math import isqrt
import math
from fxiv import (Iv, ONE, F, PI, PI2, TWO_PI, atan, asin, acos,
                  acos_lower_at, acos_upper_at)

# ------------------------------------------------------------------ constants (intervals)
SQ3 = Iv.q(3).sqrt()
HALF_SQ3 = SQ3 * Fraction(1, 2)
RSTAR = (Iv.q(Fraction(4, 3)) - 1 / SQ3).sqrt()             # R* = sqrt(4/3 - 1/sqrt3)
RT = (1 - RSTAR + RSTAR.sqr()).sqrt()                        # R_T = sqrt(1 - R* + R*^2)
PI3 = PI * Fraction(1, 3)
DEG = PI * Fraction(1, 180)
U_MAX = Fraction(275, 1024)            # >= tan(15 deg) = 2 - sqrt3: x = 2 atan u covers [0, 30 deg]
assert (2 - SQ3).hi < Iv.q(U_MAX).lo, "U_MAX must exceed tan(15 deg)"

fRSTAR = math.sqrt(4 / 3 - 1 / math.sqrt(3))
fRT = math.sqrt(1 - fRSTAR + fRSTAR ** 2)


def fx(n):
    """fixed-point int -> float (display only)."""
    return n / ONE


def to_fx_floor(q):
    """Fraction -> largest fixed-point int <= q."""
    q = Fraction(q)
    return (q.numerator << F) // q.denominator


def to_fx_ceil(q):
    q = Fraction(q)
    return -((-(q.numerator << F)) // q.denominator)


# ------------------------------------------------------------------ slab data
class Slab:
    """R in [Rlo, Rhi] (fixed-point ints).  Derived: r = r_+(R) in [rlo, rhi] (M4),
    c_hi >= c(r) for every r in the slab (M4), and the superset t-range [tmin, tmax] of case C."""

    def __init__(self, Rlo, Rhi):
        assert Rlo <= Rhi
        self.Rlo, self.Rhi = Rlo, Rhi
        self.R = Iv(Rlo, Rhi)
        self.rlo = rp_iv(Iv.raw(Rlo)).lo
        self.rhi = rp_iv(Iv.raw(Rhi)).hi
        self.r = Iv(self.rlo, self.rhi)
        self.c_hi = c_iv(Iv.raw(self.rlo)).hi             # c decreasing: max at rlo
        self.tmin = ONE - Rhi                              # |w| >= 1 - |p| >= 1 - R
        self.tmax = ONE - self.rlo                         # |w| <= r_-(R) <= 1 - rlo

    def __repr__(self):
        return 'Slab[R in %.9f..%.9f, r+ in %.7f..%.7f]' % (fx(self.Rlo), fx(self.Rhi), fx(self.rlo), fx(self.rhi))


def rp_iv(R):
    return (1 + (R.sqr() * 4 - 3).sqrt()) * Fraction(1, 2)


def c_iv(rho):
    return asin(1 / (rho * 2)) * 2


def gamma_iv(s, rho):
    return acos((rho.sqr() + s.sqr() - 1) / ((rho * s) * 2))


def tc_iv(R):
    """t_c(R) = (sqrt3 - sqrt(4R^2-1))/2: lambda(t_c) = 60 deg (decreasing in R)."""
    return (SQ3 - (R.sqr() * 4 - 1).sqrt()) * Fraction(1, 2)


def cs_u(u):
    """(cos x, sin x) for x = 2 atan(u), natural interval extension."""
    u2 = u.sqr()
    d = 1 + u2
    return (1 - u2) / d, (u * 2) / d


def x_of_u(u):
    return atan(u) * 2


# ------------------------------------------------------------------ box bounds (case C)
def fplus_hi(t_hi, u_lo, u_hi, r_lo):
    """Upper bound (fixed-point int) of f+(x;t) = gamma(n, r) + theta over the box
    t <= t_hi, u in [u_lo, u_hi], r >= r_lo, using (M1)-(M3):
      gamma(n, r) <= gamma(n(t_hi, u_lo), r_lo),   theta <= theta(u_hi, t_hi).
    Also returns theta_hi."""
    t = Iv.raw(t_hi)
    cx, sx = cs_u(Iv.raw(u_lo))
    n2 = 1 + t.sqr() - (t * cx) * 2
    nL = isqrt(n2.lo << F)                 # nL/2^F <= sqrt(n2.lo) <= n_min
    r = Iv.raw(r_lo)
    n = Iv.raw(nL)
    cg = (r.sqr() + n.sqr() - 1) / ((r * n) * 2)
    g_hi = acos_upper_at(cg.lo)            # gamma <= acos(lower bound of cos gamma)
    cx, sx = cs_u(Iv.raw(u_hi))
    X = cx - t
    if X.lo <= 0:
        raise ValueError('cos x - t not positive')
    th_hi = atan(sx / X).hi
    return g_hi + th_hi, th_hi


def mu_hi(t_lo, t_hi, R):
    """Upper bound (int) of mu(t) = min(pi/3 - lambda/2, lambda/2) over t in [t_lo, t_hi], R in R (interval).
    lambda/2 = acos(h), h = (t^2+1-R^2)/(2t) (natural extension, clamped to [-1,1] by fxiv)."""
    t = Iv(t_lo, t_hi)
    h = (t.sqr() + 1 - R.sqr()) / (t * 2)
    L_lo = acos_lower_at(h.hi)
    L_hi = acos_upper_at(h.lo)
    return min(PI3.hi - L_lo, L_hi)


def x_lo_of(u_lo):
    return 0 if u_lo == 0 else x_of_u(Iv.raw(u_lo)).lo


def hhat_lo(slab, t_lo, t_hi, u_lo, u_hi):
    """Certified lower bound (int) of Hhat over the box, or None if the box misses the domain
    {x <= mu(t)} for every R in the slab.  Returns (bound, theta_hi)."""
    if x_lo_of(u_lo) > mu_hi(t_lo, t_hi, slab.R):
        return None
    fp, th = fplus_hi(t_hi, u_lo, u_hi, slab.rlo)
    return TWO_PI.lo - slab.c_hi - 2 * fp, th


# ------------------------------------------------------------------ derivative enclosures
def gam_s(s, rho):
    """d gamma / ds = -(s^2 - rho^2 + 1)/(s sqrt(4 rho^2 s^2 - (rho^2+s^2-1)^2))."""
    s2 = s.sqr()
    r2 = rho.sqr()
    Dl = ((r2 * s2) * 4 - (r2 + s2 - 1).sqr()).sqrt()
    return -(s2 - r2 + 1) / (s * Dl)


def fp_x(cx, sx, t, r):
    """d f+/dx = theta_x + gamma_s(n) n_x,  theta_x = (1 - t cos x)/n^2,  n_x = t sin x/n."""
    n2 = 1 + t.sqr() - (t * cx) * 2
    n = n2.sqrt()
    return (1 - t * cx) / n2 + gam_s(n, r) * (t * sx / n)


def fp_t(cx, sx, t, r):
    """d f+/dt = theta_t + gamma_s(n) n_t,  theta_t = sin x/n^2,  n_t = (t - cos x)/n."""
    n2 = 1 + t.sqr() - (t * cx) * 2
    n = n2.sqrt()
    return sx / n2 + gam_s(n, r) * ((t - cx) / n)


def window_edge(t, R):
    """cos delta, sin delta, delta'(t) at the window edge x = delta(t) = pi/3 - acos(h):
    cos delta = h/2 + (sqrt3/2) sqrt(1-h^2),  sin delta = (sqrt3/2) h - sqrt(1-h^2)/2,
    delta' = h'/sqrt(1-h^2),  h' = (t^2 - 1 + R^2)/(2 t^2)."""
    h = (t.sqr() + 1 - R.sqr()) / (t * 2)
    hp = (t.sqr() - 1 + R.sqr()) / (t.sqr() * 2)
    sq = (1 - h.sqr()).sqrt()
    cx = h * Fraction(1, 2) + HALF_SQ3 * sq
    sx = HALF_SQ3 * h - sq * Fraction(1, 2)
    return cx, sx, hp / sq


def g2_prime(t, R, r):
    """d/dt f+(delta(t); t) = f+_x * delta' + f+_t at x = delta(t)."""
    cx, sx, dd = window_edge(t, R)
    return fp_x(cx, sx, t, r) * dd + fp_t(cx, sx, t, r)


def K_prime(t, R, r):
    """K(t) = c(r) - gamma(1-t, r) - theta(delta(t); t);
    K'(t) = gamma_s(1-t, r) - (theta_x delta' + theta_t) at x = delta(t)."""
    cx, sx, dd = window_edge(t, R)
    n2 = 1 + t.sqr() - (t * cx) * 2
    thx = (1 - t * cx) / n2
    tht = sx / n2
    return gam_s(1 - t, r) - (thx * dd + tht)


# ------------------------------------------------------------------ float mirrors (validation only)
def rp_f(R):
    return (1 + math.sqrt(4 * R * R - 3)) / 2


def c_f(r):
    return 2 * math.asin(1 / (2 * r))


def gam_f(s, r):
    return math.acos(max(-1.0, min(1.0, (r * r + s * s - 1) / (2 * r * s))))


def h_f(t, R):
    return (t * t + 1 - R * R) / (2 * t)


def mu_f(t, R):
    hh = h_f(t, R)
    if hh >= 1:
        return 0.0
    L = math.acos(max(-1.0, hh))
    return min(math.pi / 3 - L, L)


def hhat_f(R, t, x):
    r = rp_f(R)
    n = math.sqrt(1 + t * t - 2 * t * math.cos(x))
    th = math.atan2(math.sin(x), math.cos(x) - t)
    return 2 * math.pi - c_f(r) - 2 * (gam_f(n, r) + th)


def F1_f(R):
    return 2 * math.pi - 3 * c_f(rp_f(R))


def F2_f(R):
    r = rp_f(R)
    return 2 * math.pi - c_f(R) - 2 * gam_f(R, r) - c_f(r)


# ------------------------------------------------------------------ quadtree driver
def quadtree(boxes, test, max_depth=26, budget=3_000_000, max_fail=None):
    """boxes: list of (t_lo, t_hi, u_lo, u_hi) ints.  test(box) -> ('out',) | ('ok', margin) | ('fail',).
    Splits failing boxes in both directions up to max_depth.  Returns a dict of counts, the smallest
    certified margin with its box, and the certified (box, margin) list (for float re-validation)."""
    st = {'ok': 0, 'out': 0, 'split': 0, 'FAILED': 0, 'min_margin': None, 'argmin': None,
          'failed_boxes': [], 'certified': []}
    stack = [(b, 0) for b in boxes]
    nev = 0
    while stack:
        b, d = stack.pop()
        nev += 1
        if nev > budget:                       # box budget exhausted: everything left counts as FAILED
            st['FAILED'] += 1 + len(stack)
            break
        res = test(b)
        if res[0] == 'out':
            st['out'] += 1
            continue
        if res[0] == 'ok':
            st['ok'] += 1
            m = res[1]
            if st['min_margin'] is None or m < st['min_margin']:
                st['min_margin'], st['argmin'] = m, b
            st['certified'].append((b, m))
            continue
        if d >= max_depth:
            st['FAILED'] += 1
            if len(st['failed_boxes']) < 20:
                st['failed_boxes'].append(b)
            if max_fail is not None and st['FAILED'] >= max_fail:   # negative controls: stop early
                st['FAILED'] += len(stack)
                break
            continue
        st['split'] += 1
        t0, t1, u0, u1 = b
        tm = (t0 + t1) // 2
        um = (u0 + u1) // 2
        for (a, bb) in ((t0, tm), (tm, t1)):
            for (c, dd) in ((u0, um), (um, u1)):
                stack.append(((a, bb, c, dd), d + 1))
    return st
