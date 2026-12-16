"""
fxiv.py -- self-contained outward-rounded interval arithmetic (C2 second check).

Representation: a real x is stored as an integer n meaning n / 2**F (fixed point,
F fractional bits).  An interval Iv(lo, hi) encloses every real in [lo/2^F, hi/2^F].
Every operation rounds the lower end DOWN (floor) and the upper end UP (ceil), using
exact Python integer arithmetic only.  No floating point and no mpmath is used in any
computation whose result is certified.

Transcendentals:
  atan  : argument reduction atan(x) = pi/2 - atan(1/x) (x>1), then three exact
          half-angle steps y -> y/(1+sqrt(1+y^2)) (monotone, rounded in the safe
          direction), then the alternating Taylor series with the remainder bounded
          by the first omitted term (valid for 0 <= y <= 1).
  pi    : 16 atan(1/5) - 4 atan(1/239) (Machin), same Taylor bounds.
  asin, acos, arg(box) are built from atan.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
from fractions import Fraction
from math import isqrt

F = 64
ONE = 1 << F


def _fl(n, d):          # floor(n/d), d != 0
    return n // d


def _ce(n, d):          # ceil(n/d), d != 0
    return -((-n) // d)


class Iv:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError('empty interval')
        self.lo = lo
        self.hi = hi

    # ---- constructors -------------------------------------------------------
    @staticmethod
    def q(x):
        """Enclosure of an exact rational (int, Fraction, or decimal string)."""
        x = Fraction(x)
        n = x.numerator << F
        d = x.denominator
        return Iv(_fl(n, d), _ce(n, d))

    @staticmethod
    def raw(n):
        """Exactly representable fixed-point number n/2^F."""
        return Iv(n, n)

    def hull(self, o):
        return Iv(min(self.lo, o.lo), max(self.hi, o.hi))

    # ---- arithmetic -----------------------------------------------------------
    def __add__(a, b):
        if not isinstance(b, Iv):
            b = Iv.q(b)
        return Iv(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return Iv(-a.hi, -a.lo)

    def __sub__(a, b):
        if not isinstance(b, Iv):
            b = Iv.q(b)
        return Iv(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return Iv.q(b) - a

    def __mul__(a, b):
        if not isinstance(b, Iv):
            if isinstance(b, int):
                return Iv(a.lo * b, a.hi * b) if b >= 0 else Iv(a.hi * b, a.lo * b)
            b = Iv.q(b)
        p1 = a.lo * b.lo
        p2 = a.lo * b.hi
        p3 = a.hi * b.lo
        p4 = a.hi * b.hi
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        return Iv(mn >> F, -((-mx) >> F))

    __rmul__ = __mul__

    def sqr(a):
        if a.lo >= 0:
            return Iv((a.lo * a.lo) >> F, -((-(a.hi * a.hi)) >> F))
        if a.hi <= 0:
            return Iv((a.hi * a.hi) >> F, -((-(a.lo * a.lo)) >> F))
        m = max(-a.lo, a.hi)
        return Iv(0, -((-(m * m)) >> F))

    def __truediv__(a, b):
        if not isinstance(b, Iv):
            b = Iv.q(b)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError('interval division by interval containing 0')
        n1 = a.lo << F
        n2 = a.hi << F
        qs_lo = (_fl(n1, b.lo), _fl(n1, b.hi), _fl(n2, b.lo), _fl(n2, b.hi))
        qs_hi = (_ce(n1, b.lo), _ce(n1, b.hi), _ce(n2, b.lo), _ce(n2, b.hi))
        return Iv(min(qs_lo), max(qs_hi))

    def __rtruediv__(a, b):
        return Iv.q(b) / a

    def sqrt(a):
        if a.lo < 0:
            raise ValueError('sqrt of interval with negative part')
        lo = isqrt(a.lo << F)
        h = a.hi << F
        hi = isqrt(h)
        if hi * hi < h:
            hi += 1
        return Iv(lo, hi)

    def abs(a):
        if a.lo >= 0:
            return Iv(a.lo, a.hi)
        if a.hi <= 0:
            return Iv(-a.hi, -a.lo)
        return Iv(0, max(-a.lo, a.hi))

    # ---- certain comparisons ----------------------------------------------------
    def lt(a, b):           # certainly a < b
        if not isinstance(b, Iv):
            b = Iv.q(b)
        return a.hi < b.lo

    def gt(a, b):
        if not isinstance(b, Iv):
            b = Iv.q(b)
        return a.lo > b.hi

    # ---- display -------------------------------------------------------------------
    def f(self):            # midpoint as float (display only)
        return (self.lo + self.hi) / 2 / ONE

    def flo(self):
        return self.lo / ONE

    def fhi(self):
        return self.hi / ONE

    def width(self):
        return (self.hi - self.lo) / ONE

    def __repr__(self):
        return 'Iv[%.17g, %.17g]' % (self.lo / ONE, self.hi / ONE)


# ---------------------------------------------------------------------------------
# atan
# ---------------------------------------------------------------------------------
def _atan_taylor(Y):
    """(lo, hi) with lo <= 2^F*atan(Y/2^F) <= hi, for 0 <= Y <= ONE.
    Alternating series sum_{k>=0} (-1)^k y^(2k+1)/(2k+1); for 0<=y<=1 the terms
    decrease in magnitude, so |tail after K terms| <= y^(2K+1)/(2K+1)."""
    assert 0 <= Y <= ONE
    yy = Y * Y
    y2lo = yy >> F
    y2hi = -((-yy) >> F)
    plo = phi = Y                     # enclosure of 2^F * y^(2k+1)
    slo = shi = 0
    k = 0
    while True:
        d = 2 * k + 1
        tlo = plo // d
        thi = -((-phi) // d)
        if k % 2 == 0:
            slo += tlo
            shi += thi
        else:
            slo -= thi
            shi -= tlo
        plo = (plo * y2lo) >> F
        phi = -((-(phi * y2hi)) >> F)
        k += 1
        rem = -((-phi) // (2 * k + 1))  # >= 2^F * y^(2k+1)/(2k+1), the next term
        if rem <= 1 or k > 400:
            break
    return slo - rem, shi + rem


def _half_lo(Y):
    """lower bound of 2^F * tan(atan(y)/2) = y/(1+sqrt(1+y^2)), y = Y/2^F >= 0."""
    s2 = ONE * ONE + Y * Y
    r = isqrt(s2)
    if r * r < s2:
        r += 1                         # ceil sqrt -> denominator rounded up
    return (Y << F) // (ONE + r)


def _half_hi(Y):
    s2 = ONE * ONE + Y * Y
    r = isqrt(s2)                      # floor sqrt -> denominator rounded down
    return -((-(Y << F)) // (ONE + r))


def _atan_small_bounds(X):
    """0 <= X <= ONE."""
    ylo = yhi = X
    for _ in range(3):
        ylo = _half_lo(ylo)
        yhi = _half_hi(yhi)
    lo = _atan_taylor(ylo)[0]
    hi = _atan_taylor(min(yhi, ONE))[1]
    return 8 * lo, 8 * hi


# pi via Machin's formula (atan monotone: atan(floor(1/5)) <= atan(1/5) etc.)
_a5 = (_atan_taylor(ONE // 5)[0], _atan_taylor(-((-ONE) // 5))[1])
_a239 = (_atan_taylor(ONE // 239)[0], _atan_taylor(-((-ONE) // 239))[1])
PI = Iv(16 * _a5[0] - 4 * _a239[1], 16 * _a5[1] - 4 * _a239[0])
PI2 = Iv(PI.lo >> 1, -((-PI.hi) >> 1))
TWO_PI = Iv(2 * PI.lo, 2 * PI.hi)


def atan_bounds(X):
    """(lo, hi) enclosing 2^F * atan(X / 2^F) for any integer X."""
    if X < 0:
        lo, hi = atan_bounds(-X)
        return -hi, -lo
    if X > ONE:
        n = ONE * ONE
        ulo = n // X
        uhi = -((-n) // X)
        alo = _atan_small_bounds(ulo)[0]
        ahi = _atan_small_bounds(uhi)[1]
        return PI2.lo - ahi, PI2.hi - alo
    return _atan_small_bounds(X)


def atan(a):
    """interval atan (monotone increasing)."""
    return Iv(atan_bounds(a.lo)[0], atan_bounds(a.hi)[1])


def asin_bounds(X):
    """enclosure of 2^F*asin(X/2^F) for |X| < ONE (asin = atan(x/sqrt(1-x^2)))."""
    if X == 0:
        return 0, 0
    x = Iv(X, X)
    w = x / (Iv.q(1) - x.sqr()).sqrt()
    return atan_bounds(w.lo)[0], atan_bounds(w.hi)[1]


def asin(a):
    """interval asin on [-1,1] (monotone increasing)."""
    lo = -PI2.hi if a.lo <= -ONE else asin_bounds(a.lo)[0]
    hi = PI2.hi if a.hi >= ONE else asin_bounds(a.hi)[1]
    return Iv(lo, hi)


def acos_lower_at(X):
    """a lower bound (int) of acos on [-1,1] at the point X/2^F, i.e. of acos(min(max(x,-1),1)).
    For X >= ONE returns 0; for X <= -ONE returns PI.lo (acos(-1) = pi)."""
    if X >= ONE:
        return 0
    if X <= -ONE:
        return PI.lo
    return PI2.lo - asin_bounds(X)[1]


def acos_upper_at(X):
    """an upper bound (int) of acos at X/2^F (X <= -ONE -> PI.hi, X >= ONE -> 0)."""
    if X <= -ONE:
        return PI.hi
    if X >= ONE:
        return 0
    return PI2.hi - asin_bounds(X)[0]


def acos(a):
    """interval acos (monotone decreasing), arguments clamped to [-1,1]:
    lower end acos(a.hi), upper end acos(a.lo)."""
    lo = acos_lower_at(a.hi)
    hi = acos_upper_at(a.lo)
    if hi < lo:          # can only happen for a thin interval at |x| = 1 rounding; widen
        lo, hi = hi, lo
    return Iv(lo, hi)


def arg_box(X, Y):
    """Enclosure of arg(x+iy) over the box X x Y (must avoid the origin), returned in
    one continuous branch: (-pi/2,pi/2) if x>0, (0,pi) if y>0, (pi/2,3pi/2) if x<0,
    (-pi,0) if y<0 (first applicable rule)."""
    if X.lo > 0:
        return atan(Y / X)
    if Y.lo > 0:
        return PI2 - atan(X / Y)
    if X.hi < 0:
        return PI + atan(Y / X)
    if Y.hi < 0:
        return -PI2 - atan(X / Y)
    raise ValueError('arg_box: box meets an axis cross through the origin')


def shift2pi(m):
    """interval m*2pi."""
    return TWO_PI * m


# ---------------------------------------------------------------------------------
# circular gap certification
# ---------------------------------------------------------------------------------
def arc_free(a, b, cuts):
    """True iff (certainly) every cut interval avoids every translate (a,b)+2pi*m of
    the open arc (a,b).  a, b are integers (fixed point), cuts are Iv's of width < 2pi.
    Criterion: for some m, cut.lo >= b + 2pi(m-1) and cut.hi <= a + 2pi m."""
    for c in cuts:
        ok = False
        for m in (0, 1, -1, 2, -2, 3, -3):
            lo_need = (Iv.raw(b) + shift2pi(m - 1)).hi
            hi_need = (Iv.raw(a) + shift2pi(m)).lo
            if c.lo >= lo_need and c.hi <= hi_need:
                ok = True
                break
        if not ok:
            return False
    return True


def normalize(c):
    """shift a cut interval by a multiple of 2pi so that its midpoint is near [0,2pi)."""
    mid = (c.lo + c.hi) // 2
    k = mid // TWO_PI.lo
    if k == 0:
        return c
    return c - shift2pi(k)


def best_certified_gap(cuts, c_hi):
    """Return (margin_int, a, b) for the best certified cut-free open arc (a,b) with
    margin = (b-a) - c_hi (integers), or None if no candidate certifies.
    The arc candidates are the spaces between consecutive normalized cut intervals."""
    cs = sorted((normalize(c) for c in cuts), key=lambda c: c.lo)
    n = len(cs)
    best = None
    run = None
    for j in range(n):
        run = cs[j].hi if run is None else max(run, cs[j].hi)
        a = run
        if j + 1 < n:
            b = cs[j + 1].lo
        else:
            b = cs[0].lo + TWO_PI.lo
        if b - a <= c_hi:
            continue
        if b - a >= TWO_PI.lo:
            continue
        if not arc_free(a, b, cs):
            continue
        m = (b - a) - c_hi
        if best is None or m > best[0]:
            best = (m, a, b)
    return best
