"""
n4_boxes.py -- Route B: brute-force interval certificate of
        min_{i valid} W_i(g) <= R* - K|g| - B|g|^2      for all |g| <= smax,
for the closed-form V_i witnesses W_i of n4_common (each a valid same-colour unit pair, so
R_II(T) <= W_i).  The orientation is fixed (rotation invariance of D_R and of R_II); g ranges over
the whole disk, so no reflection or 120-degree symmetry and no monotonicity argument is used.

(L) LOCAL LEMMA, |g| <= s0.  In coordinates (a, b) = (g.e_i, g.e_i^perp), W_i = sqrt(1/4 + t^2),
    t = a - rho/2 + sqrt(1 - b^2).  Exactly: W_i(0) = sqrt(1/4 + c^2) = R* (identity in Q(sqrt3)) and
    grad W_i(0) = (t/W, t t_b/W)(0) = (c/R*, 0) = (2 kappa*, 0).  Hessian:
       W_aa = 1/(4W^3), W_ab = t_b/(4W^3), W_bb = t_b^2/(4W^3) + t t_bb/W,
       t_b = -b/sqrt(1-b^2), t_bb = -(1-b^2)^(-3/2).
    Lam := interval upper bound of the Gershgorin bound max(W_aa+|W_ab|, W_bb+|W_ab|) >= lambda_max(H)
    over the square |a|,|b| <= s0 (which contains the disk |g| <= s0 and every Taylor segment).
    Taylor: W_i(g) <= R* + 2 kappa* a_i + (Lam/2)|g|^2.  Choosing i with a_i <= -|g|/2 (the e_i are
    120 deg apart) and noting |b_i| <= s0 < 1/2 (validity):  W_i <= R* - kappa*|g| + (Lam/2)|g|^2,
    which is <= R* - K|g| - B|g|^2 on 0 < |g| <= s0 provided (Lam/2 + B) s0 <= kappa* - K  [checked].
(B) BOXES, s0 <= |g| <= smax.  Dyadic boxes of [-17/32, 17/32]^2; a box is skipped if it lies inside
    |g| <= s0 (covered by (L)) or outside |g| <= smax; otherwise it is verified if for some i the
    interval enclosure gives |b_i| < 1/2 on the whole box and W_i.hi < (R* - K M - B M^2).lo, where
    M >= max_{box}|g| (the right side is decreasing in |g|).  Failing boxes are quadrisected down to
    side hmin.  A box is counted FAILED if it is still unverified at side < hmin, or if the claim is
    refuted at its centre (every witness there is certainly invalid or certainly too large).

Options: --kappa K (rational, or 'kstar'), --beta B, --s0, --smax, --hmin-log2.
Falsified claims (e.g. --kappa 0.5, or --smax 0.62 beyond the validity range) must give FAILED > 0.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import argparse
import time
from fractions import Fraction

import math
from n4_common import Iv, ONE, F, RHO, C, RSTAR, KSTAR, QUARTER, E, EP, witness, ktag, gmax

ap = argparse.ArgumentParser()
ap.add_argument('--kappa', default='2/5')
ap.add_argument('--beta', default='0')
ap.add_argument('--s0', default='3/100')
ap.add_argument('--smax', default='13/25')          # 0.52 > gmax(R_T) = 0.50914
ap.add_argument('--hmin-log2', type=int, default=16)  # smallest box side 2^-16
ap.add_argument('--maxfail-print', type=int, default=5)
ap.add_argument('--no-local', action='store_true', help='annulus only: skip the local lemma (reported as not applied)')
ap.add_argument('--R1-offset', default=None,
                help="R8 domain: all vertices in D_R1, R1 = R* + offset; sets smax := certified upper bound of gmax(R1)")
ap.add_argument('--bmax', default='1/2', help='witness validity |b_i| < bmax (<= 1/2); margin 30deg - arcsin(bmax)')
args = ap.parse_args()

kstar = args.kappa == 'kstar'
K = KSTAR if kstar else Iv.q(Fraction(args.kappa))
B = Iv.q(Fraction(args.beta))
s0 = Fraction(args.s0)
smax = Fraction(args.smax)
bmax = Fraction(args.bmax)
assert 0 < bmax <= Fraction(1, 2) and s0 < bmax
BMAX2 = Iv.q(bmax * bmax)
if args.R1_offset is not None:
    R1 = RSTAR + Iv.q(Fraction(args.R1_offset))
    gm = gmax(R1)
    smax = Fraction(gm.hi, ONE)            # dyadic, certified >= gmax(R1)
    print('R8 domain: unit triangles with all vertices in D_R1, R1 = R* + %s in [%.12f, %.12f];' % (
        args.R1_offset, R1.flo(), R1.fhi()))
    print('           |g| < gmax(R1) in [%.12f, %.12f]  ->  boxes cover the disk |g| <= smax = %.12f' % (
        gm.flo(), gm.fhi(), float(smax)))
if bmax < Fraction(1, 2):
    print('witness validity demanded: |b_i| < %s on every box, i.e. u_i at least %.4f deg from every excluded direction' % (
        args.bmax, 30 - math.degrees(math.asin(float(bmax)))))
S0 = Iv.q(s0)
t0 = time.time()
print('Route B: claim  min_i W_i(g) <= R* - %s|g| - %s|g|^2  on |g| <= %s  (local lemma on |g| <= %s)' % (
    args.kappa, args.beta, args.smax if args.R1_offset is None else 'gmax(R1)', args.s0))
failed = 0

# ---------------------------------------------------------------- (L) local lemma
assert s0 < Fraction(1, 2)
A = Iv(-S0.hi, S0.hi)
Bb = Iv(-S0.hi, S0.hi)
b2 = Bb.sqr()
sq = (1 - b2).sqrt()
t = A - RHO * Fraction(1, 2) + sq
W = (QUARTER + t.sqr()).sqrt()
W3 = W * W.sqr()
tb = -(Bb / sq)
tbb = -(1 / (sq * sq.sqr()))
Waa = 1 / (W3 * 4)
Wab = tb / (W3 * 4)
Wbb = tb.sqr() / (W3 * 4) + t * tbb / W
absab = Wab.abs()
Lam = max((Waa + absab).hi, (Wbb + absab).hi)
LamI = Iv(Lam, Lam)
lhs = (LamI * Fraction(1, 2) + B) * S0
rhs = KSTAR - K
local_ok = lhs.hi <= rhs.lo or args.no_local
print('  (L) value at 0: R* exactly (identity 1/4 + c^2 = R*^2); gradient (c/R*, 0) = (2kappa*, 0) exactly')
print('      Hessian bounds on |a|,|b| <= s0: W_aa <= %.5f, |W_ab| <= %.5f, W_bb <= %.5f  ->  Lam = %.6f' % (
    Waa.fhi(), absab.fhi(), Wbb.fhi(), Lam / ONE))
print('      need (Lam/2 + B) s0 = %.6g <= kappa* - K = %.6g : %s' % (lhs.fhi(), rhs.flo(),
      'NOT APPLIED (--no-local: annulus-only run)' if args.no_local else ('PASS' if lhs.hi <= rhs.lo else 'FAIL')))
if not local_ok:
    failed += 1
    print('      largest radius the local lemma covers for this (K,B): %s' % (
        '%.6g' % (rhs.flo() / (Lam / ONE / 2 + B.fhi())) if rhs.lo > 0 else 'none (K > kappa*)'))

# ---------------------------------------------------------------- (B) boxes
L2 = 17 * (ONE >> 5)                     # 17/32 in fixed point
side0 = ONE >> 5                          # 1/32
N0 = 34
HMIN = ONE >> args.hmin_log2
S2_num, S2_den = (s0 * s0).numerator, (s0 * s0).denominator
M2_num, M2_den = (smax * smax).numerator, (smax * smax).denominator
ONE2 = ONE * ONE


def nmin2(x0, x1, y0, y1):
    dx = 0 if x0 <= 0 <= x1 else min(abs(x0), abs(x1))
    dy = 0 if y0 <= 0 <= y1 else min(abs(y0), abs(y1))
    return dx * dx + dy * dy


def nmax2(x0, x1, y0, y1):
    dx = max(abs(x0), abs(x1))
    dy = max(abs(y0), abs(y1))
    return dx * dx + dy * dy


def rhs_at_norm2(n2):
    """enclosure of R* - K M - B M^2 at M = sqrt(n2)/2^F (n2 in units 2^-2F)."""
    M = Iv(n2 >> F, -((-n2) >> F)).sqrt()
    return RSTAR - K * M - B * M.sqr()


def point_refuted(xc, yc):
    GX, GY = Iv(xc, xc), Iv(yc, yc)
    r = rhs_at_norm2(xc * xc + yc * yc)
    for i in range(3):
        ex, ey = E[i]
        px, py = EP[i]
        b = GX * px + GY * py
        bb = b.sqr()
        if bb.lo >= BMAX2.hi:
            continue                       # certainly invalid (for the demanded margin)
        if not bb.hi < BMAX2.lo:
            return False                   # undetermined validity
        Wc = witness(GX, GY, i, BMAX2)
        if not Wc.lo > r.hi:
            return False
    return True


stats = {'verified': 0, 'inner': 0, 'outer': 0, 'split': 0, 'by_i': [0, 0, 0], 'minside': side0,
         'unresolved': 0, 'refuted': 0}
area = {'verified': 0, 'inner': 0, 'outer': 0, 'failed': 0}   # exact integer areas (units 2^-2F)
fails = []
stack = []
for ix in range(N0):
    for iy in range(N0):
        x0 = -L2 + ix * side0
        y0 = -L2 + iy * side0
        stack.append((x0, x0 + side0, y0, y0 + side0))
while stack:
    x0, x1, y0, y1 = stack.pop()
    if nmin2(x0, x1, y0, y1) * M2_den > M2_num * ONE2:
        stats['outer'] += 1
        area['outer'] += (x1 - x0) * (y1 - y0)
        continue
    if nmax2(x0, x1, y0, y1) * S2_den <= S2_num * ONE2:
        stats['inner'] += 1
        area['inner'] += (x1 - x0) * (y1 - y0)
        continue
    GX, GY = Iv(x0, x1), Iv(y0, y1)
    r = rhs_at_norm2(nmax2(x0, x1, y0, y1))
    # try the witness with the smallest a_i at the box centre first
    xc, yc = (x0 + x1) / 2 / ONE, (y0 + y1) / 2 / ONE
    order = sorted(range(3), key=lambda i: xc * E[i][0].f() + yc * E[i][1].f())
    ok = False
    for i in order:
        Wb = witness(GX, GY, i, BMAX2)
        if Wb is not None and Wb.hi < r.lo:
            ok = True
            stats['by_i'][i] += 1
            break
    if ok:
        stats['verified'] += 1
        area['verified'] += (x1 - x0) * (y1 - y0)
        continue
    side = max(x1 - x0, y1 - y0)
    xm, ym = (x0 + x1) // 2, (y0 + y1) // 2
    if (xm * xm + ym * ym) * M2_den <= M2_num * ONE2 and point_refuted(xm, ym):   # centre inside the domain
        stats['refuted'] += 1
        area['failed'] += (x1 - x0) * (y1 - y0)
        failed += 1
        fails.append(('refuted at centre', xm / ONE, ym / ONE, side / ONE))
        continue
    if side < HMIN:
        stats['unresolved'] += 1
        area['failed'] += (x1 - x0) * (y1 - y0)
        failed += 1
        fails.append(('unresolved', xm / ONE, ym / ONE, side / ONE))
        continue
    stats['split'] += 1
    stats['minside'] = min(stats['minside'], side // 2)
    stack.extend([(x0, xm, y0, ym), (xm, x1, y0, ym), (x0, xm, ym, y1), (xm, x1, ym, y1)])

print('  (B) boxes: verified %d (by witness V_1,V_2,V_3: %s), skipped inner %d, outer %d, splits %d, smallest side %.3g' % (
    stats['verified'], stats['by_i'], stats['inner'], stats['outer'], stats['split'], stats['minside'] / ONE))
print('      refuted-at-centre %d, unresolved at hmin %d' % (stats['refuted'], stats['unresolved']))
tot = sum(area.values())
cover_ok = tot == (2 * L2) ** 2
print('      exact area accounting: verified+inner+outer+failed = %s of the square [-17/32,17/32]^2 -> %s' % (
    Fraction(tot, (2 * L2) ** 2), 'complete tiling' if cover_ok else 'GAP'))
if not cover_ok:
    failed += 1
for f in fails[:args.maxfail_print]:
    print('      failed box: %s at g=(%.6f, %.6f) |g|=%.6f side %.3g' % (f[0], f[1], f[2], (f[1] ** 2 + f[2] ** 2) ** 0.5, f[3]))
print('Route B: time %.1fs, FAILED: %d' % (time.time() - t0, failed))
if failed == 0:
    print('Route B CERTIFIED: R_II(T) <= min_i W_i <= R* - %s|g| - %s|g|^2 for every unit triangle with |g| <= %.9f%s' % (
        args.kappa, args.beta, float(smax), '' if args.R1_offset is None else
        ' (contains every unit triangle with all vertices in D_R1, R1 = R* + %s)' % args.R1_offset))
