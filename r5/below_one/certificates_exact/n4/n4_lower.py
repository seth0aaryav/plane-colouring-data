"""
n4_lower.py -- certified LOWER bound for R_II(T) at one given unit triangle T (orientation fixed,
p_1 at 90 deg; centroid g rational).  Used (i) to prove R_II(centred) >= R* - eps, so that with
the witness R_II(centred) = R* (the equality case of N4), and (ii) as a rigorous NEGATIVE CONTROL:
it proves that falsified versions R_II(T) <= R* - K|g| (K = 0.5, K = 0.41) are actually false.

Completeness of the candidate set (RHOMBUS LEMMA, proof in the report): a unit pair x in C_k,
y in C_j (k != j) is a translate y = x + (p_j - p_k), or has y = p_k or x = p_j; vertices are
colour-change points, never on an open forced arc.  A unit pair on one circle is a +-60 deg
rotation about its centre.  Translates have push normals s_x u and s_y u: only same-side ones are
valid; rotations are always valid (normals 60 or 120 deg apart).  In this orientation every
colour-change direction on every C_k is a multiple of 60 deg, so each 60-deg piece
[60m, 60m+60] lies in one forced arc of each circle.  Hence
  R_II(T) = min over colour-matched (piece, circle pair/rotation, sides) of
            min_{phi in piece} h(phi),  h = max(|p + e(phi)|, |q + e(phi + d)|),
with (p, q, d) = (p_k, p_j, 0) for translates and (p_k, p_k, 60 deg) for rotations (the infimum over
the open piece equals the minimum over its closure).
Colours: computed EXACTLY in Q(sqrt3) from the band rule (Lemma B, E3 sec. 1.2) and the quadrant
colours (3a) at each vertex (E3's forced(), here in exact arithmetic), and checked against E2's table.
Bounds: h is 1-Lipschitz in phi.  phi = 60m + psi with e(psi) the rational point
((1-tau^2)/(1+tau^2), 2tau/(1+tau^2)), tau rational in [0, tau_N], tau_N^2 >= 1/3 (so psi covers
[0, 60 deg]).  On [tau_l, tau_l+1] the angle gap is <= 2(tau_l+1 - tau_l) =: 2D, so
min h >= (h_l + h_l+1)/2 - D; intervals below the target are bisected.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import argparse
import time
from fractions import Fraction

from n4_common import Iv, ONE, F, SQ3, RHO, RSTAR, KSTAR, Q3

ap = argparse.ArgumentParser()
ap.add_argument('--g', default='0,0', help='centroid gx,gy (rationals), orientation p_1 at 90 deg')
ap.add_argument('--kappa', default=None, help='test claim R_II <= R* - K|g| (needs |g| rational: g on an axis)')
ap.add_argument('--eps', default='1/1000000000', help='for g = 0: target R* - eps')
ap.add_argument('--maxdepth', type=int, default=40)
ap.add_argument('--target', default=None, help='explicit rational target L: certify R_II(T) > L')
ap.add_argument('--witness-gap', default=None,
                help='rational eps: target = (min_i W_i(g)).lo - eps, i.e. certify R_II(T) = W(T) up to eps')
args = ap.parse_args()
t0 = time.time()
gx, gy = (Fraction(v) for v in args.g.split(','))
GX, GY = Iv.q(gx), Iv.q(gy)
s2 = gx * gx + gy * gy

# ---------------------------------------------------------------- exact Q(sqrt3) geometry
def qsign(a):
    p, q = a.p, a.q
    if q == 0:
        return (p > 0) - (p < 0)
    if p == 0:
        return (q > 0) - (q < 0)
    if (p > 0) == (q > 0):
        return 1 if p > 0 else -1
    return (1 if p > 0 else -1) if p * p > 3 * q * q else (1 if q > 0 else -1)


H = Fraction(1, 2)
S = Q3(0, H)                         # sqrt3/2
COS30 = [Q3(1), S, Q3(H), Q3(0), Q3(-H), Q3(0) - S, Q3(-1), Q3(0) - S, Q3(-H), Q3(0), Q3(H), S]
SIN30 = [Q3(0), Q3(H), S, Q3(1), S, Q3(H), Q3(0), Q3(-H), Q3(0) - S, Q3(-1), Q3(0) - S, Q3(-H)]


def e30(n):                          # e(30 n deg), exact
    return COS30[n % 12], SIN30[n % 12]


rho = Q3(0, Fraction(1, 3))
OFFQ = [(e30(3 + 4 * k)[0] * rho, e30(3 + 4 * k)[1] * rho) for k in range(3)]   # rho e(90 + 120k)


def forced_exact(k, n30, side):
    """forced colour just outside (side=+1) / inside (-1) C_k at direction e(30 n30 deg) (E3 rule)."""
    i, j = [m for m in range(3) if m != k]
    ax, ay = OFFQ[i][0] - OFFQ[k][0], OFFQ[i][1] - OFFQ[k][1]
    bx, by = OFFQ[j][0] - OFFQ[k][0], OFFQ[j][1] - OFFQ[k][1]
    ux, uy = e30(n30)
    vx, vy = (Q3(0) - ux, Q3(0) - uy) if side > 0 else (ux, uy)
    det = ax * by - ay * bx
    sl = qsign(vx * by - vy * bx) * qsign(det)
    sm = qsign(ax * vy - ay * vx) * qsign(det)
    assert sl != 0 and sm != 0
    if sl > 0 and sm > 0:
        return 0
    if sl < 0 and sm < 0:
        return k + 1
    if sl > 0:
        return j + 1
    return i + 1


# colour of piece m (phi in (60m, 60m+60)) on circle k, side +1/-1
COL = {(k, m, sd): forced_exact(k, 2 * m + 1, sd) for k in range(3) for m in range(6) for sd in (1, -1)}
# cross-check with E2's table (g1_RII.BASE rule, orientation 0)
BASE = [(+1, 0, 120, 1), (+1, 120, 180, 3), (+1, 180, 300, 2), (+1, 300, 360, 0),
        (-1, 0, 120, 2), (-1, 120, 180, 0), (-1, 180, 300, 1), (-1, 300, 360, 3)]
sig = {0: 0, 1: 2, 2: 3, 3: 1}
tab_bad = 0
for k in range(3):
    mrot = (k - 2) % 3
    for (sd, lo, hi, cc) in BASE:
        for _ in range(mrot):
            cc = sig[cc]
        lo2 = (lo + 120 * mrot) % 360
        for m in range(6):
            if (60 * m - lo2) % 360 < hi - lo and COL[(k, m, sd)] != cc:
                tab_bad += 1
print('exact band-rule colour table vs E2 table (3b): %d mismatches over 36 (circle, piece, side) entries' % tab_bad)

# ---------------------------------------------------------------- candidates
cands = []
for k in range(3):
    for j in range(k + 1, 3):
        for m in range(6):
            for sd in (1, -1):
                if COL[(k, m, sd)] == COL[(j, m, sd)]:
                    cands.append(('translate C%d,C%d %s' % (k + 1, j + 1, 'out' if sd > 0 else 'in'), k, j, m, 0,
                                  COL[(k, m, sd)]))
for k in range(3):
    for m in range(6):
        for sa in (1, -1):
            for sb in (1, -1):
                if COL[(k, m, sa)] == COL[(k, (m + 1) % 6, sb)]:
                    cands.append(('rotation C%d %s/%s' % (k + 1, 'out' if sa > 0 else 'in', 'out' if sb > 0 else 'in'),
                                  k, k, m, 1, COL[(k, m, sa)]))


def q3iv(a):
    return Iv.q(a.p) + Iv.q(a.q) * SQ3


VERT = [(GX + q3iv(OFFQ[k][0]), GY + q3iv(OFFQ[k][1])) for k in range(3)]
ROT = [(q3iv(e30(2 * m)[0]), q3iv(e30(2 * m)[1])) for m in range(7)]     # e(60 m)


def hlow(k, j, m, d, tau, cache={}):
    key = (k, j, m, d, tau)
    if key in cache:
        return cache[key]
    T2 = tau * tau
    cx, sy = Iv.q((1 - T2) / (1 + T2)), Iv.q(2 * tau / (1 + T2))
    best = None
    for (vk, mm) in ((k, m), (j, m + d)):
        c, s = ROT[mm % 6]
        ex = c * cx - s * sy
        ey = s * cx + c * sy
        X, Y = VERT[vk][0] + ex, VERT[vk][1] + ey
        r = (X.sqr() + Y.sqr()).sqrt().lo
        best = r if best is None else max(best, r)
    cache[key] = best
    return best


# target
if args.witness_gap is not None:
    from n4_common import witness
    Ws = [w for w in (witness(GX, GY, i) for i in range(3)) if w is not None]
    Wmin = min(Ws, key=lambda w: w.lo)
    target = Iv(Wmin.lo, Wmin.lo) - Iv.q(Fraction(args.witness_gap))
    claim = None
    print('closed-form witness value W(T) = min_i W_i in [%.15f, %.15f]; target W(T) - %s' % (
        Wmin.flo(), Wmin.fhi(), args.witness_gap))
elif args.target is not None:
    target = Iv.q(Fraction(args.target))
    claim = None
elif args.kappa is not None:
    assert gx == 0 or gy == 0, 'use g on an axis so that |g| is rational'
    sabs = abs(gx) + abs(gy)
    target = RSTAR - Iv.q(Fraction(args.kappa)) * Iv.q(sabs)
    claim = 'R_II(T) <= R* - %s|g|  (|g| = %s)' % (args.kappa, sabs)
else:
    target = RSTAR - Iv.q(Fraction(args.eps))
    claim = None
TGT = target.hi                     # certify h >= TGT/2^F > target
tauN = Fraction(1, 1)
while (tauN * 0.999) ** 2 * 3 >= 1:
    tauN *= Fraction(999, 1000)
assert 3 * tauN * tauN >= 1
N0 = 64
results = []
unres = 0
for (name, k, j, m, d, col) in cands:
    stack = [(Fraction(0), tauN, 0)]
    lb_min = None
    worst_tau = None
    while stack:
        a, b, dep = stack.pop()
        if dep == 0 and b - a > tauN / N0:
            stp = (b - a) / N0
            stack.extend((a + l * stp, a + (l + 1) * stp, 1) for l in range(N0))
            continue
        ha, hb = hlow(k, j, m, d, a), hlow(k, j, m, d, b)
        D = b - a
        Dhi = -((-(D.numerator << F)) // D.denominator)       # ceil(D * 2^F)
        lb = (ha + hb) // 2 - Dhi
        if lb > TGT:
            lb_min = lb if lb_min is None else min(lb_min, lb)
            continue
        if dep >= args.maxdepth:
            unres += 1
            lb_min = lb if lb_min is None else min(lb_min, lb)
            worst_tau = a
            continue
        mid = (a + b) / 2
        stack.extend([(a, mid, dep + 1), (mid, b, dep + 1)])
    results.append((lb_min, name, m, col, worst_tau))
results.sort()
print('T: g = (%s, %s), orientation p_1 at 90 deg;  %d colour-matched valid candidates (%d translate, %d rotation)' % (
    gx, gy, len(cands), sum(c[0].startswith('t') for c in cands), sum(c[0].startswith('r') for c in cands)))
print('target: R_II(T) > %.15f' % (target.f()))
print('lowest certified candidate bounds:')
for (lb, name, m, col, wt) in results[:6]:
    print('   %-26s piece (%3d,%3d) deg colour %d : min h >= %.15f%s' % (
        name, 60 * m, 60 * m + 60, col, lb / ONE, '' if wt is None else '  UNRESOLVED'))
LB = results[0][0] / ONE
print('certified: R_II(T) >= %.15f   (time %.1fs)' % (LB, time.time() - t0))
nfail = unres + tab_bad
if claim:
    print('negative control: the claim %s is %s' % (claim, 'FALSE at this T (certified: R_II(T) > R* - K|g|)'
                                                     if nfail == 0 else 'not refuted'))
print('LOWER-BOUND FAILED: %d' % nfail)
