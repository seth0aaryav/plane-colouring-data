# Rigorous interval helpers built on mpmath.iv (outward-rounded interval arithmetic).
# Only iv operations and monotonicity arguments are used for anything that enters a certificate.
# Floats appear only as (a) box endpoints / chosen parameters, which are exact binary numbers, and
# (b) outward-rounded copies of interval endpoints, used for bookkeeping on the circle with explicit slack.
import math
from mpmath import iv, mpf, mp

iv.dps = 30
mp.dps = 30
SLACK = 1e-12               # absorbs float rounding in circle bookkeeping (margins certified are >= 1e-5 rad)
TWO_PI = 2*math.pi          # float; |TWO_PI - 2pi| < 3e-16, absorbed by SLACK
INV_SQRT3 = 1/iv.sqrt(iv.mpf(3))

def I(a, b=None):
    """interval with exact float/string endpoints."""
    if b is None: b = a
    return iv.mpf([a, b])

def lo(x):
    """float <= lower endpoint of interval x"""
    return math.nextafter(float(x.a), -math.inf)

def hi(x):
    """float >= upper endpoint of interval x"""
    return math.nextafter(float(x.b), math.inf)

def acos_pt(c):
    """interval enclosing acos(c) for a real (mpf) c, clamped to [-1,1]."""
    if c >= 1: return iv.mpf(0)
    if c <= -1: return iv.pi
    C = iv.mpf(c)
    t = 1 - C**2
    if t.a < 0: t = iv.mpf([0, t.b])
    return iv.atan2(iv.sqrt(t), C)

def acos_bounds(c_lo, c_hi):
    """acos is decreasing: for c in [c_lo,c_hi] cap [-1,1], acos(c) in [acos(c_hi), acos(c_lo)].
    Returns (g_lo, g_hi) floats, or None if [c_lo,c_hi] misses [-1,1]."""
    if c_lo > 1 or c_hi < -1: return None
    return lo(acos_pt(min(c_hi, mpf(1)))), hi(acos_pt(max(c_lo, mpf(-1))))

def chord_hi(rho):
    """float upper bound (rad) for the unit-chord angle 2 asin(1/(2 rho)) on |x| = rho (rho exact, > 1/2)."""
    X = 1/(2*iv.mpf(rho))
    return 2*hi(iv.atan2(X, iv.sqrt(1 - X**2))) + 1e-15

def rpm_iv(R):
    """intervals for r-, r+ at radius R (exact decimal string / float / iv)."""
    Rv = iv.mpf(R)
    q = iv.sqrt(4*Rv**2 - 3)
    return (1 - q)/2, (1 + q)/2

def cfun(s, rho):
    """interval for (rho^2 + s^2 - 1)/(2 rho s) written as (s - (1-rho^2)/s)/(2 rho), increasing in s>0 when rho<1."""
    S = iv.mpf(s); r = iv.mpf(rho)
    return (S - (1 - r**2)/S)/(2*r)

_gcache = {}
def gamma_bounds(s_lo, s_hi, rho):
    """Rigorous float bounds for gamma(s,rho) = acos((rho^2+s^2-1)/(2 rho s)) over s in [s_lo,s_hi], 0<s_lo, rho<1.
    Monotonicity: c(s) increasing in s, acos decreasing.  None if no s in the range gives a cut."""
    key = (s_lo, s_hi, rho)
    if key in _gcache: return _gcache[key]
    c1 = cfun(s_lo, rho).a; c2 = cfun(s_hi, rho).b
    out = acos_bounds(c1, c2)
    if len(_gcache) < 2_000_000: _gcache[key] = out
    return out

def norm_intervals(ints):
    """ints: list of (a,b) floats with b>=a (angles, any real).  Returns merged sorted list of intervals in [0,2pi]
    whose union contains every point of the inputs mod 2pi (with SLACK), or 'FULL'."""
    out = []
    for a, b in ints:
        a -= SLACK; b += SLACK
        if b - a >= TWO_PI - 1e-9: return 'FULL'
        k = math.floor(a/TWO_PI)
        a2 = a - k*TWO_PI - SLACK; b2 = b - k*TWO_PI + SLACK
        if a2 < 0:
            out.append((a2 + TWO_PI, TWO_PI)); out.append((0.0, b2))
        elif b2 > TWO_PI:
            out.append((a2, TWO_PI)); out.append((0.0, b2 - TWO_PI))
        else:
            out.append((a2, b2))
    out.sort()
    merged = []
    for a, b in out:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged

def max_free_arc(ints):
    """Lower bound (rad) for the length of the longest arc of the circle that meets none of the given angular intervals."""
    M = norm_intervals(ints)
    if M == 'FULL': return 0.0
    if not M: return TWO_PI - 1e-9
    gaps = [M[i+1][0] - M[i][1] for i in range(len(M) - 1)]
    gaps.append(M[0][0] + TWO_PI - M[-1][1])
    return max(gaps) - 4*SLACK

def cut_intervals(alpha_lo, alpha_hi, g):
    """cuts at alpha +- gamma with alpha in [alpha_lo,alpha_hi], gamma in [g0,g1] -> two angular intervals."""
    if g is None: return []
    g0, g1 = g
    return [(alpha_lo - g1, alpha_hi - g0), (alpha_lo + g0, alpha_hi + g1)]

def free_arc_witness(ints):
    """Like max_free_arc but also returns the witness arc (a, b) (radians, b may exceed 2pi): the open arc (a,b)
    meets none of the intervals.  Returns (length_lower_bound, a, b) or (0, None, None)."""
    M = norm_intervals(ints)
    if M == 'FULL': return 0.0, None, None
    if not M: return TWO_PI - 1e-9, 0.0, TWO_PI - 1e-9
    best = (-1, None, None)
    for i in range(len(M)):
        a = M[i][1]
        b = M[i+1][0] if i + 1 < len(M) else M[0][0] + TWO_PI
        if b - a > best[0]: best = (b - a, a, b)
    return best[0] - 4*SLACK, best[1], best[2]
