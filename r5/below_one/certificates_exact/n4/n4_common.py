"""
n4_common.py -- constants and the closed-form V_i witness for N4, in exact fixed-point
interval arithmetic (fxiv.py, copied unchanged from ../c2; sha256 printed by run_all.sh).

Conventions (E2 sec. 3, E3 sec. 1.3).  A unit triangle T has centroid g and circumradius
rho = 1/sqrt3; its vertices are p_i = g + rho*e_i (i = 1, 2, 3 counterclockwise).  By the
rotation invariance of D_R we fix the orientation: e_1 = (0,1), e_2 = (-sqrt3/2,-1/2),
e_3 = (sqrt3/2,-1/2) (p_1 at 90 deg, as in E2's verts(g, 0)), and let g range over a disk.

The V_i witness ({i,j,k} = {1,2,3}): with a_i = g.e_i, b_i = g.e_i^perp (e^perp = e
rotated by +90 deg) and, when |b_i| < 1/2,
    u_i = sqrt(1-b_i^2) e_i - b_i e_i^perp ,   x = p_k + u_i ,   y = p_j + u_i = x + (p_j - p_k).
|x - y| = |p_j - p_k| = 1.  The direction u_i is within 30 deg of e_i iff |b_i| < 1/2; that open
30-deg window is exactly the overlap of the two band-forced V_i arcs (C_k outside and C_j
outside, both colour i; E2 table (3b), E3 sec. 1.3).  Both points are pushed along u_i (parallel
normals).  The midpoint (x+y)/2 = t_i e_i with t_i = a_i - rho/2 + sqrt(1-b_i^2), so
    |x| = |y| = W_i(g) = sqrt(1/4 + t_i^2).
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fxiv import Iv, ONE, F  # noqa: E402

HALF = Fraction(1, 2)
QUARTER = Iv.q(Fraction(1, 4))
SQ3 = Iv.q(3).sqrt()
RHO = 1 / SQ3                                   # circumradius of a unit triangle
C = 1 - RHO * HALF                              # c = 1 - rho/2
RSTAR = (Iv.q(Fraction(4, 3)) - RHO).sqrt()     # R* = sqrt(4/3 - 1/sqrt3)
KSTAR = C / (RSTAR * 2)                         # kappa* = c/(2R*) = 0.4090552...
RT = (1 - RSTAR + RSTAR.sqr()).sqrt()           # R_T = sqrt(1 - R* + R*^2)

# vertex directions e_i and e_i^perp in the fixed orientation (exact algebraic, enclosed)
E = [(Iv.q(0), Iv.q(1)),
     (-(SQ3 * HALF), Iv.q(Fraction(-1, 2))),
     (SQ3 * HALF, Iv.q(Fraction(-1, 2)))]
EP = [(-ey, ex) for (ex, ey) in E]


def gmax(R):
    """largest centroid offset of a unit triangle inside the closed disk of radius R:
    (sqrt(4R^2-1) - 1/sqrt3)/2  (E3 sec. 1.4; proof in the report)."""
    return ((4 * R.sqr() - 1).sqrt() - RHO) * HALF


def witness(GX, GY, i, bmax2=None):
    """Interval enclosure of W_i over the box GX x GY, or None if validity |b_i| < bmax
    (default bmax = 1/2: open arcs) is not certain on the whole box.  |b_i| <= bmax < 1/2 puts u_i
    at angular distance >= 30 deg - arcsin(bmax) from every excluded (colour-change) direction
    of C_k and C_j."""
    ex, ey = E[i]
    px, py = EP[i]
    a = GX * ex + GY * ey
    b = GX * px + GY * py
    b2 = b.sqr()
    if not b2.hi < (QUARTER if bmax2 is None else bmax2).lo:
        return None
    t = a - RHO * HALF + (1 - b2).sqrt()
    return (QUARTER + t.sqr()).sqrt()


def ktag(k):
    return 'kappa*' if k is None else str(k)


# ---------------- exact arithmetic in Q(sqrt3) for the identities -------------------------
class Q3:
    """p + q*sqrt3 with p, q rational (exact)."""
    __slots__ = ('p', 'q')

    def __init__(self, p, q=0):
        self.p, self.q = Fraction(p), Fraction(q)

    def __add__(a, b):
        b = b if isinstance(b, Q3) else Q3(b)
        return Q3(a.p + b.p, a.q + b.q)

    def __sub__(a, b):
        b = b if isinstance(b, Q3) else Q3(b)
        return Q3(a.p - b.p, a.q - b.q)

    def __mul__(a, b):
        b = b if isinstance(b, Q3) else Q3(b)
        return Q3(a.p * b.p + 3 * a.q * b.q, a.p * b.q + a.q * b.p)

    def __eq__(a, b):
        b = b if isinstance(b, Q3) else Q3(b)
        return a.p == b.p and a.q == b.q

    def __repr__(self):
        return '(%s + %s*sqrt3)' % (self.p, self.q)


def exact_identities():
    """Returns list of (name, bool) for the exact algebraic identities used."""
    rho = Q3(0, Fraction(1, 3))          # 1/sqrt3 = sqrt3/3
    c = Q3(1) - rho * Fraction(1, 2)
    rs2 = Q3(Fraction(4, 3)) - rho       # R*^2 by definition
    out = []
    out.append(('1/4 + c^2 == R*^2  (value of every W_i at g = 0)',
                Q3(Fraction(1, 4)) + c * c == rs2))
    out.append(('3*rho^2 == 1', rho * rho * 3 == Q3(1)))
    out.append(('(sqrt3/2)*rho == 1/2  (validity threshold |b| < 1/2 <=> |g| < rho on the worst ray)',
                Q3(0, Fraction(1, 2)) * rho == Q3(Fraction(1, 2))))
    out.append(('c - rho == 1 - sqrt3/2', c - rho == Q3(1, Fraction(-1, 2))))
    return out
