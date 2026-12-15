"""
geom.py -- constants and rigorous geometric primitives for the C2 second check.
All certified quantities are fxiv intervals; floats are used only to *choose*
witnesses (test radii, arcs), never to decide a certificate.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
from fractions import Fraction
import numpy as np
from fxiv import Iv, ONE, F, PI, PI2, TWO_PI, acos, asin, arg_box, acos_lower_at, acos_upper_at

# ---------------- exact constants as intervals ----------------
SQ3 = Iv.q(3).sqrt()
RSTAR = (Iv.q(Fraction(4, 3)) - 1 / SQ3).sqrt()            # R* = sqrt(4/3 - 1/sqrt3)
RT = (1 - RSTAR + RSTAR.sqr()).sqrt()                        # R_T = sqrt(1 - R* + R*^2)
RUP = Iv.q(Fraction('0.9416468'))                            # upper end of uniform range
RUP2 = RUP.sqr()
_disc = (4 * RUP2 - 3).sqrt()
RM_UP = (1 - _disc) * Fraction(1, 2)                         # r_-(R_up)
RP_UP = (1 + _disc) * Fraction(1, 2)                         # r_+(R_up)
RM_UP2 = RM_UP.sqr()
RP_UP2 = RP_UP.sqr()
RT2 = RT.sqr()
RSTAR2 = RSTAR.sqr()

# vertex offsets e_j/sqrt3 of the standard-orientation unit triangle (centre g):
# e_0 at 90 deg, e_1 at 210 deg, e_2 at 330 deg
INV_SQ3 = 1 / SQ3
HALF_INV_SQ3 = INV_SQ3 * Fraction(1, 2)
OFF = [(Iv.q(0), INV_SQ3),
       (Iv.q(Fraction(-1, 2)), -HALF_INV_SQ3),
       (Iv.q(Fraction(1, 2)), -HALF_INV_SQ3)]

# float versions (for witness search only)
fRSTAR = RSTAR.f()
fRT = RT.f()
fRUP = 0.9416468
fRM_UP = RM_UP.f()
fRP_UP = RP_UP.f()
fOFF = np.array([[0.0, 1 / np.sqrt(3)], [-0.5, -0.5 / np.sqrt(3)], [0.5, -0.5 / np.sqrt(3)]])


def dy(x):
    """dyadic interval enclosing a float or Fraction exactly (thin if dyadic)."""
    return Iv.q(Fraction(x))


def rho_below_rstar(r, bits=40):
    """A dyadic test radius <= r, rounded down to 2^-bits, and certified < R*, > 1/2."""
    n = int(np.floor(r * 2 ** bits))
    val = Fraction(n, 2 ** bits)
    I = Iv.q(val)
    assert I.lo == I.hi
    if not (I.hi < RSTAR.lo):
        val = Fraction(int(RSTAR.lo >> (F - bits)) - 1, 2 ** bits)
        I = Iv.q(val)
    assert I.hi < RSTAR.lo and I.lo > (ONE >> 1)
    return I


# ---------------- rigorous primitives ----------------
def fcos(s, rho):
    """(rho^2 + s^2 - 1)/(2 rho s) as an interval (natural extension)."""
    return (rho.sqr() + s.sqr() - 1) / ((rho * s) * 2)


def gamma_range(s, rho):
    """Enclosure of gamma(s',rho') = acos f(s',rho') over s' in s, rho' in rho.
    Uses: for 0<s,rho<1, f is increasing in s and in rho (df/ds = (s^2-rho^2+1)/(2 rho s^2),
    df/drho = (rho^2-s^2+1)/(2 s rho^2)), so f ranges in [f(s.lo,rho.lo), f(s.hi,rho.hi)].
    Returns None if f < -1 on the whole box (circle never reaches the test circle).
    If f may be < -1 somewhere, the upper end is pi (conservative: phantom cuts)."""
    assert s.lo > 0 and rho.lo > 0 and s.hi < ONE and rho.hi < ONE
    fmax = fcos(Iv.raw(s.hi), Iv.raw(rho.hi))
    fmin = fcos(Iv.raw(s.lo), Iv.raw(rho.lo))
    if fmax.hi < -ONE:
        return None
    lo = acos_lower_at(fmax.hi)      # gamma >= acos(max f) >= acos(fmax.hi)
    hi = acos_upper_at(fmin.lo)      # gamma <= acos(min f) <= acos(fmin.lo)  (pi if <= -1)
    return Iv(lo, hi)


def chord_hi(rho):
    """upper bound of c(rho) = 2 asin(1/(2 rho)) (rho thin or interval; c decreasing)."""
    x = 1 / (Iv.raw(rho.lo) * 2)
    return (asin(x) * 2).hi


def tri_vertices(GX, GY):
    """vertex boxes of the standard-orientation unit triangle with centre in GX x GY."""
    return [(GX + ox, GY + oy) for (ox, oy) in OFF]


def norm2(P):
    return P[0].sqr() + P[1].sqr()


def cuts_for_point(theta, s, rho):
    """cut intervals theta +- gamma for a point with arg in theta, |p| in s."""
    g = gamma_range(s, rho)
    if g is None:
        return []
    return [theta - g, theta + g]


# ---------------- float helpers (witness search / validation only) ----------------
def f_arc_ok(th, s, rho, a, b):
    """float re-check of a witness: every cut th_k +- gamma(s_k,rho) avoids the open arc
    (a,b) mod 2pi, and b - a > c(rho).  Returns (ok, slack_rad)."""
    th = np.asarray(th, float)
    s = np.asarray(s, float)
    f = (rho * rho + s * s - 1) / (2 * rho * s)
    has = f >= -1
    g = np.arccos(np.clip(f, -1, 1))
    cuts = np.concatenate([(th - g)[has], (th + g)[has]])
    L = b - a
    rel = (cuts - a) % (2 * np.pi)          # position of each cut measured from a, in [0,2pi)
    inside = (rel > 1e-12) & (rel < L - 1e-12)
    slack = L - 2 * np.arcsin(1 / (2 * rho))
    return (not inside.any()) and slack > 0, slack


# ---------------- float helpers (witness search only) ----------------
def f_margins(th, s, rhos):
    """th, s: arrays (k,) of point args and radii; rhos: array (m,).
    Returns array (m,) of maxgap - c(rho) (radians), float."""
    th = np.asarray(th, float)[None, :]
    s = np.asarray(s, float)[None, :]
    r = np.asarray(rhos, float)[:, None]
    f = (r * r + s * s - 1) / (2 * r * s)
    has = f >= -1
    g = np.arccos(np.clip(f, -1, 1))
    cm = np.where(has, th - g, np.nan)
    cp = np.where(has, th + g, np.nan)
    cuts = np.concatenate([cm, cp], axis=1) % (2 * np.pi)
    cuts = np.sort(cuts, axis=1)  # nans go last
    out = np.empty(len(rhos))
    for i in range(len(rhos)):
        c = cuts[i][~np.isnan(cuts[i])]
        if len(c) == 0:
            out[i] = 2 * np.pi
            continue
        d = np.diff(np.concatenate([c, [c[0] + 2 * np.pi]]))
        out[i] = d.max()
    return out - 2 * np.arcsin(1 / (2 * rhos))
