"""
n4_analytic.py -- Route A: sharp N4 by a one-variable reduction; every numerical constant is
checked in outward-rounded fixed-point interval arithmetic (fxiv), identities in exact Q(sqrt3).

THEOREM A.  Let rho = 1/sqrt3, R* = sqrt(4/3 - rho), c = 1 - rho/2, kappa* = c/(2R*).
For every unit triangle T with centroid g, 0 < s = |g| < rho, and every orientation:
    R_II(T) <= F(s) := sqrt(1/4 + (sqrt(1 - 3s^2/4) - (rho+s)/2)^2) < R* - kappa* s - beta s^2,
with beta = 1/10; and R_II(T) <= F(0) = R* when g = 0.

Proof (each step is elementary; the bracketed checks are done below):
 (1) [n4_common docstring] for each i with |b_i| < 1/2 the V_i witness is a valid same-colour
     pair (open forced arcs, parallel push normals) with |x| = |y| = W_i = sqrt(1/4 + t_i^2),
     t_i = a_i - rho/2 + sqrt(1 - b_i^2), a_i = g.e_i, b_i = g.e_i^perp.  So R_II(T) <= W_i.
 (2) The e_i are 120 deg apart, so some i has a_i <= -s/2; also a_i >= -s and b_i^2 = s^2 - a_i^2
     <= 3s^2/4 < 1/4 for s < rho  [exact: (sqrt3/2) rho = 1/2].  So this V_i witness is valid.
 (3) With b^2 = s^2 - a^2, tau(a) = a - rho/2 + sqrt(1 - s^2 + a^2) has tau'(a) = 1 + a/sqrt(1-s^2+a^2)
     >= 0 (as 1 - s^2 >= 0).  Hence 0 < c - s = tau(-s) <= t_i <= tau(-s/2) = t_F(s)
     [check: c - rho > 0], and W_i <= F(s) = sqrt(1/4 + t_F^2).
 (4) sqrt(1-x) <= 1 - x/2 gives 0 < t_F(s) <= v(s) := c - s/2 - 3s^2/8, so with 1/4 + c^2 = R*^2
     [exact identity]:  F^2 <= 1/4 + v^2 = R*^2 - c s + (1/4 - 3c/4) s^2 + (3/8) s^3 + (9/64) s^4.
 (5) (R* - k s - b s^2)^2 = R*^2 - 2R*k s + (k^2 - 2R*b) s^2 + 2kb s^3 + b^2 s^4, so
     F^2 - (R* - k s - b s^2)^2 <= L s + s^2 P(s),   L = 2R*k - c,
     P(s) = A0 + A1 s + A2 s^2,  A0 = 1/4 - 3c/4 - k^2 + 2R*b,  A1 = 3/8 - 2kb,  A2 = 9/64 - b^2.
     For k = kappa*, L = 0 exactly (definition of kappa*).  [checks: L <= 0; A2 >= 0, so P is
     convex and P < 0 on [0, rho] follows from P(0) < 0 and P(rho) < 0; R* - k rho - b rho^2 > 0.]
     Hence F(s) < R* - k s - b s^2 for 0 < s < rho.                                        QED
DOMAIN: a unit triangle in the closed disk of radius R has |g| <= gmax(R) = (sqrt(4R^2-1) - rho)/2,
and gmax(R) < rho iff R < 1 (exact).  So Theorem A covers every T in D_R for every R < 1, in
particular all R in (R*, R_T] (gmax(R_T) = 0.50914, checked below).

Options: --kappa K (default kappa*), --beta B (default 1/10).  A falsified claim (e.g. --kappa 0.5)
must report FAILED > 0.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import argparse
from fractions import Fraction

from n4_common import Iv, ONE, RHO, C, RSTAR, KSTAR, RT, QUARTER, gmax, exact_identities

ap = argparse.ArgumentParser()
ap.add_argument('--kappa', default=None, help='slope to certify (default: kappa* exactly)')
ap.add_argument('--beta', default='1/10', help='quadratic coefficient (rational)')
args = ap.parse_args()

kstar = args.kappa is None
K = KSTAR if kstar else Iv.q(Fraction(args.kappa))
B = Iv.q(Fraction(args.beta))
failed = 0
checks = 0


def check(name, ok, detail=''):
    global failed, checks
    checks += 1
    if not ok:
        failed += 1
    print('  [%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))


print('Route A (analytic N4), kappa = %s, beta = %s' % ('kappa*' if kstar else args.kappa, args.beta))
print('  R* in [%.15f, %.15f]   kappa* in [%.12f, %.12f]   R_T ~ %.12f' % (
    RSTAR.flo(), RSTAR.fhi(), KSTAR.flo(), KSTAR.fhi(), RT.f()))
for name, ok in exact_identities():
    check('exact: ' + name, ok)

check('c - rho > 0  (t_i >= c - s > 0 for s < rho)', (C - RHO).gt(0), '(c - rho = %.6f)' % (C - RHO).f())

# step (5)
if kstar:
    L_ok = True
    detail = '(L = 2R*kappa* - c = 0 exactly by definition)'
else:
    L = RSTAR * K * 2 - C
    L_ok = L.hi <= 0
    detail = '(L in [%.6g, %.6g])' % (L.flo(), L.fhi())
check('linear coefficient L = 2R*k - c <= 0', L_ok, detail)

A0 = QUARTER - C * Fraction(3, 4) - K.sqr() + RSTAR * B * 2
A1 = Iv.q(Fraction(3, 8)) - K * B * 2
A2 = Iv.q(Fraction(9, 64)) - B.sqr()
P_rho = A0 + A1 * RHO + A2 * RHO.sqr()
check('A2 = 9/64 - b^2 >= 0  (P convex)', A2.lo >= 0, '(A2 = %.6f)' % A2.f())
check('P(0) = A0 < 0', A0.hi < 0, '(A0 in [%.9f, %.9f])' % (A0.flo(), A0.fhi()))
check('P(rho) < 0', P_rho.hi < 0, '(P(rho) in [%.9f, %.9f])' % (P_rho.flo(), P_rho.fhi()))
base = RSTAR - K * RHO - B * RHO.sqr()
check('R* - k rho - b rho^2 > 0', base.lo > 0, '(= %.6f)' % base.f())

# domain
g_star = gmax(RSTAR)
g_T = gmax(RT)
check('gmax(R_T) < rho  (every unit triangle in D_R, R <= R_T, is covered)', g_T.hi < RHO.lo,
      '(gmax(R*) = %.6f, gmax(R_T) = %.6f, rho = %.6f)' % (g_star.f(), g_T.f(), RHO.f()))

# R8 re-targeting (monotonicity): N4 is needed only for triangles with all vertices in D_R1, R1 = R* + 1e-3
from fxiv import asin, PI
from n4_common import SQ3
R1 = RSTAR + Iv.q(Fraction(1, 1000))
g1 = gmax(R1)
bR8 = SQ3 * Fraction(1, 2) * g1                 # |b_i| <= (sqrt3/2)|g| for the chosen witness (step 2)
check('R8 domain: gmax(R* + 1e-3) < rho', g1.hi < RHO.lo, '(gmax(R1) in [%.9f, %.9f])' % (g1.flo(), g1.fhi()))
marg = (Iv.q(Fraction(1, 6)) * PI - asin(Iv.q(Fraction(37, 100)))) * 180 / PI    # 30 deg - asin(0.37), in degrees
check('R8 domain: chosen witness has |b_i| <= (sqrt3/2) gmax(R1) < 0.37, i.e. >= 30 deg - asin(0.37) from every excluded direction',
      bR8.hi < Iv.q(Fraction(37, 100)).lo and marg.lo > 0,
      '(|b| <= %.6f; angular margin >= %.4f deg)' % (bR8.fhi(), marg.flo()))

# illustration only (thin-point evaluations; the proof is steps (1)-(5) above)
print('  illustration: F(s) vs R* - k s - b s^2 at sample points (interval point evaluations)')
for s_ in ('1/10000', '1/1000', '1/100', '1/10', '3/10', '42/100', '50914/100000', '57/100'):
    s = Iv.q(Fraction(s_))
    tF = (1 - s.sqr() * Fraction(3, 4)).sqrt() - (RHO + s) * Fraction(1, 2)
    Fs = (QUARTER + tF.sqr()).sqrt()
    rhs = RSTAR - K * s - B * s.sqr()
    print('    s=%-12s F(s)=%.12f  bound=%.12f  (F-R*)/s=%.6f  margin=%.3e' % (
        s_, Fs.f(), rhs.f(), ((Fs - RSTAR) / s).f(), (rhs - Fs).f()))

print('Route A: %d checks, FAILED: %d' % (checks, failed))
if failed == 0:
    print('Route A CERTIFIED: R_II(T) <= F(|g|) < R* - %s|g| - %s|g|^2 for 0 < |g| < 1/sqrt3; R_II(T) <= R* at g = 0'
          % ('kappa*' if kstar else args.kappa, args.beta))
