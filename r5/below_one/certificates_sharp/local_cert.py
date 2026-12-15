"""
local_cert.py -- C2 certificate of the local lemma at the centred triangle.

Standard-orientation unit triangle with centre g:  p_j = g + e_j/sqrt3,
e_0 = 90 deg, e_1 = 210 deg, e_2 = 330 deg.  Test circle |x| = rho.
theta_j = arg p_j,  s_j = |p_j|,  gamma_j = gamma(s_j, rho) = acos((rho^2+s_j^2-1)/(2 rho s_j)).
V-arc of vertex i: open arc from A_i = theta_{i-1}+gamma_{i-1} to B_i = theta_{i+1}-gamma_{i+1},
length V_i(g,rho) = B_i - A_i (in (0,2pi)).

Square Q = [-t0,t0]^2 (t0 = 1/16), rho in J = [R*, R*+h] (h = 2^-10).  Certified:
 (B1) every g in Q is g = t v, t in [0,t0], v on the boundary of [-1,1]^2.  For each piece
      of the boundary there is ONE index i with  grad_g V_i(t v, rho) . v > 0  for all v in
      the piece, t in [0,t0], rho in J.  Hence V_i(g,rho) >= V_i(0,rho) = 4pi/3 - 2 gamma(1/sqrt3,rho).
 (B2) for every g in Q, rho in J, i in {0,1,2}: the four other cut points avoid the hull
      [A_i.lo, B_i.hi] (mod 2pi), and 0 < B_i - A_i < 2pi.  So the V-arc is a gap.
 (B3) exact: 4pi/3 - 2 gamma(1/sqrt3, rho) - c(rho) is strictly increasing in rho and = 0 at R*.
Conclusion: for every g in Q and rho in (R*, R*+h], max gap >= V(0,rho) > c(rho).

Derivative formula (derived by hand, checked against finite differences in x_local.py):
  grad theta_j = (-p_jy, p_jx)/s_j^2,  grad s_j = p_j/s_j,
  dgamma/ds = -(s^2 - rho^2 + 1) / (s * sqrt(4 rho^2 s^2 - (rho^2 + s^2 - 1)^2)),
  grad V_i . v = cross(p_{i+1},v)/s_{i+1}^2 - cross(p_{i-1},v)/s_{i-1}^2
                 - gs(s_{i+1}) dot(p_{i+1},v)/s_{i+1} - gs(s_{i-1}) dot(p_{i-1},v)/s_{i-1},
  cross(p,v) = p_x v_y - p_y v_x.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
from fractions import Fraction
import numpy as np
from fxiv import Iv, ONE, F, PI, TWO_PI, arc_free, normalize, shift2pi
from geom import (RSTAR, SQ3, OFF, fRSTAR, fOFF, gamma_range, chord_hi, arg_box, norm2)

T0 = Fraction(1, 16)
H = Fraction(1, 1024)
BOUND = 0                              # certify grad V_i . v > BOUND (0 for the real run)
if '--bound' in sys.argv:              # NEGATIVE CONTROL: the true minimum is 2 (at t = 0)
    BOUND = Fraction(sys.argv[sys.argv.index('--bound') + 1])
BOUND_INT = Iv.q(BOUND).hi
VALIDATE = '--validate' in sys.argv
RHO = Iv(RSTAR.lo, (RSTAR + Iv.q(H)).hi)        # J = [R*, R*+h] (outward)

t_start = time.time()
FAILED = 0


# ------------------------------------------------------------------ (B1)
def dV_iv(i, GX, GY, VX, VY, rho):
    """interval enclosure of grad_g V_i(g,rho) . v over g in GX x GY, v in VX x VY, rho."""
    r2 = rho.sqr()
    out = []
    for j in ((i + 1) % 3, (i - 1) % 3):
        px = GX + OFF[j][0]
        py = GY + OFF[j][1]
        s2 = px.sqr() + py.sqr()
        s = s2.sqrt()
        cr = px * VY - py * VX
        dt = px * VX + py * VY
        delta = (r2 * s2) * 4 - (r2 + s2 - 1).sqr()
        gs = -(s2 - r2 + 1) / (s * delta.sqrt())
        out.append((cr / s2, gs * dt / s))
    (c_p, g_p), (c_m, g_m) = out
    return c_p - c_m - g_p - g_m


def edge_v(edge, W):
    """direction box v for an edge piece W of the boundary of [-1,1]^2."""
    one = Iv.q(1)
    if edge == 'R':
        return one, W
    if edge == 'T':
        return W, one
    if edge == 'L':
        return -one, W
    if edge == 'B':
        return W, -one
    raise ValueError


def f_dV(i, g, v, rho):
    P = g[None, :] + fOFF
    s2 = (P ** 2).sum(1)
    s = np.sqrt(s2)
    cr = P[:, 0] * v[1] - P[:, 1] * v[0]
    dt = P @ v
    gs = -(s2 - rho ** 2 + 1) / (s * np.sqrt(4 * rho ** 2 * s2 - (rho ** 2 + s2 - 1) ** 2))
    ip, im = (i + 1) % 3, (i - 1) % 3
    return cr[ip] / s2[ip] - cr[im] / s2[im] - gs[ip] * dt[ip] / s[ip] - gs[im] * dt[im] / s[im]


def fvec(edge, w):
    return {'R': (1.0, w), 'T': (w, 1.0), 'L': (-1.0, w), 'B': (w, -1.0)}[edge]


B1_cells = 0
B1_min = None


def verify_cell(edge, wlo, whi, tlo, thi, i, depth):
    """verify grad V_i . v > 0 on (w in [wlo,whi]) x (t in [tlo,thi]) x J; bisect on failure."""
    global B1_cells, B1_min
    W = Iv.q(wlo).hull(Iv.q(whi))
    T = Iv.q(tlo).hull(Iv.q(thi))
    VX, VY = edge_v(edge, W)
    GX = T * VX
    GY = T * VY
    try:
        d = dV_iv(i, GX, GY, VX, VY, RHO)
        ok = d.lo > BOUND_INT
    except (ValueError, ZeroDivisionError):
        ok = False
        d = None
    if ok:
        B1_cells += 1
        v = d.lo / ONE
        B1_min = v if B1_min is None else min(B1_min, v)
        return True
    if depth >= (6 if BOUND else 12):
        return False
    wm = (wlo + whi) / 2
    tm = (tlo + thi) / 2
    return all(verify_cell(edge, a, b, c, e, i, depth + 1)
               for (a, b) in ((wlo, wm), (wm, whi)) for (c, e) in ((tlo, tm), (tm, thi)))


B1_pieces = []


def do_piece(edge, wlo, whi, depth=0):
    """choose an index i for the whole piece of directions and verify all t in [0,t0]."""
    global FAILED
    wm = float((wlo + whi) / 2)
    v = np.array(fvec(edge, wm))
    order = np.argsort([-f_dV(k, np.zeros(2), v, fRSTAR) for k in range(3)])
    for i in order:
        i = int(i)
        nt = 8
        ok = all(verify_cell(edge, wlo, whi, T0 * k / nt, T0 * (k + 1) / nt, i, 0) for k in range(nt))
        if ok:
            B1_pieces.append((edge, wlo, whi, i))
            return
    if depth >= (3 if BOUND else 8):
        FAILED += 1
        if not BOUND:
            print('B1 FAILED piece', edge, float(wlo), float(whi))
        return
    m = (wlo + whi) / 2
    do_piece(edge, wlo, m, depth + 1)
    do_piece(edge, m, whi, depth + 1)


NW = 16
for edge in ('R', 'T', 'L', 'B'):
    for k in range(NW):
        do_piece(edge, Fraction(-1) + Fraction(2 * k, NW), Fraction(-1) + Fraction(2 * (k + 1), NW))

if BOUND:
    print('NEGATIVE CONTROL: demanded grad V_i . v > %s; failed direction pieces: %d (failures expected)'
          % (BOUND, FAILED))
    sys.exit(0)
# coverage check of the boundary: pieces must tile each edge [-1,1]
for edge in ('R', 'T', 'L', 'B'):
    ps = sorted((a, b) for (e, a, b, i) in B1_pieces if e == edge)
    cur = Fraction(-1)
    for a, b in ps:
        assert a == cur, ('gap in coverage', edge, a, cur)
        cur = b
    assert cur == 1
print('(B1) direction pieces: %d, interval cells: %d, smallest certified lower bound of grad V_i.v: %.4f'
      % (len(B1_pieces), B1_cells, B1_min))
print('(B1) index used per piece (edge: i-sequence):')
for edge in ('R', 'T', 'L', 'B'):
    print('   ', edge, ''.join(str(i) for (e, a, b, i) in sorted(B1_pieces, key=lambda z: z[1]) if e == edge))


# ------------------------------------------------------------------ (B2)
def cuts_box(GX, GY, rho):
    th, ga = [], []
    for j in range(3):
        px = GX + OFF[j][0]
        py = GY + OFF[j][1]
        th.append(arg_box(px, py))
        s = norm2((px, py)).sqrt()
        g = gamma_range(s, rho)
        assert g is not None
        ga.append(g)
    return th, ga


B2_boxes = 0
B2_min_sep = None   # smallest angular clearance between the hull and the other cuts (rad)
B2_min_len = None


def check_B2(GX, GY):
    global B2_boxes, B2_min_sep, B2_min_len
    th, ga = cuts_box(GX, GY, RHO)
    for i in range(3):
        ip, im = (i + 1) % 3, (i - 1) % 3
        A = th[im] + ga[im]
        B = th[ip] - ga[ip]
        L = B - A
        m = int(np.floor(L.f() / (2 * np.pi)))
        B = B - shift2pi(m)
        L = B - A
        if not (L.lo > 0 and L.hi < TWO_PI.lo):
            return False
        others = [th[im] - ga[im], th[ip] + ga[ip], th[i] - ga[i], th[i] + ga[i]]
        a, b = A.lo, B.hi
        if not arc_free(a, b, others):
            return False
        # clearance (display only)
        for c in others:
            c = normalize(c)
            for mm in (-1, 0, 1, 2):
                cc = c + shift2pi(mm)
                sep = min(abs(cc.lo - b), abs(a - cc.hi)) / ONE
                if (cc.lo >= b or cc.hi <= a):
                    B2_min_sep = sep if B2_min_sep is None else min(B2_min_sep, sep)
                    break
        B2_min_len = L.lo / ONE if B2_min_len is None else min(B2_min_len, L.lo / ONE)
    B2_boxes += 1
    return True


def b2_rec(x0, x1, y0, y1, depth):
    global FAILED
    GX = Iv.q(x0).hull(Iv.q(x1))
    GY = Iv.q(y0).hull(Iv.q(y1))
    try:
        ok = check_B2(GX, GY)
    except (ValueError, ZeroDivisionError, AssertionError):
        ok = False
    if ok:
        return
    if depth >= 6:
        FAILED += 1
        print('B2 FAILED box', float(x0), float(x1), float(y0), float(y1))
        return
    xm = (x0 + x1) / 2
    ym = (y0 + y1) / 2
    for (a, b) in ((x0, xm), (xm, x1)):
        for (c, d) in ((y0, ym), (ym, y1)):
            b2_rec(a, b, c, d, depth + 1)


NB = 4
for kx in range(NB):
    for ky in range(NB):
        b2_rec(-T0 + 2 * T0 * kx / NB, -T0 + 2 * T0 * (kx + 1) / NB,
               -T0 + 2 * T0 * ky / NB, -T0 + 2 * T0 * (ky + 1) / NB, 0)
print('(B2) boxes: %d; min V-arc length lower bound %.4f deg; min clearance of other cuts %.4f deg'
      % (B2_boxes, np.degrees(B2_min_len), np.degrees(B2_min_sep)))

# ------------------------------------------------------------------ (B3)
# exact part: in Q(sqrt3), with x = a + b*sqrt3 stored as (a,b):
def qmul(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


Rs2 = (Fraction(4, 3), Fraction(-1, 3))                 # R*^2 = 4/3 - 1/sqrt3 = 4/3 - sqrt3/3
lhs = (4 * Rs2[0] - 1, 4 * Rs2[1])                       # 4R*^2 - 1
w = (Fraction(2), Fraction(-1, 3))                       # 2 - 1/sqrt3
ok_id = (qmul(w, w) == lhs)
print('(B3) exact identity (2 - 1/sqrt3)^2 == 4R*^2 - 1 in Q(sqrt3):', ok_id, '; 2 - 1/sqrt3 > 0: True')
if not ok_id:
    FAILED += 1
# numeric sanity: V(0,R*) - c(R*) encloses 0
s0 = INV = 1 / SQ3
R0 = RSTAR
g0 = gamma_range(Iv.raw(INV.lo).hull(Iv.raw(INV.hi)), Iv.raw(R0.lo).hull(Iv.raw(R0.hi)))
c0 = (2 * __import__('fxiv').asin(1 / (2 * R0)))
gap0 = PI * Fraction(4, 3) - 2 * g0 - c0
print('(B3) enclosure of V(0,R*) - c(R*): [%.3e, %.3e] rad (contains 0: %s)'
      % (gap0.lo / ONE, gap0.hi / ONE, gap0.lo <= 0 <= gap0.hi))
# monotonicity: d/drho of -2gamma(1/sqrt3,rho) - c(rho) > 0 since f increasing in rho (s=1/sqrt3<1)
# and c decreasing; no numerics needed.  Margin growth at R* (display only):
for dr in (1e-6, 1e-4, 1e-3):
    r = fRSTAR + dr
    s = 1 / np.sqrt(3)
    m = 4 * np.pi / 3 - 2 * np.arccos((r * r + s * s - 1) / (2 * r * s)) - 2 * np.arcsin(1 / (2 * r))
    print('    float: rho = R* + %g: V(0,rho) - c(rho) = %.6e deg' % (dr, np.degrees(m)))

if VALIDATE:
    # float re-check at random (g, rho): the assigned index i(v) has a positive ray derivative,
    # its V-arc is cut-free, and max gap >= V_i(g) >= V(0,rho) > c(rho).
    rng = np.random.default_rng(3)
    bad = 0
    npts = 20000
    t0f = float(T0)
    for _ in range(npts):
        g = rng.uniform(-t0f, t0f, 2)
        rho = fRSTAR + rng.uniform(0, float(H))
        tmax = max(abs(g[0]), abs(g[1]))
        if tmax == 0:
            continue
        v = g / tmax
        if abs(v[0]) == 1.0:
            edge, w = ('R' if v[0] > 0 else 'L'), v[1]
        else:
            edge, w = ('T' if v[1] > 0 else 'B'), v[0]
        i = [pi for (e, a, b, pi) in B1_pieces if e == edge and float(a) <= w <= float(b)][0]
        P = g[None, :] + fOFF
        th = np.arctan2(P[:, 1], P[:, 0])
        sv = np.hypot(P[:, 0], P[:, 1])
        ga = np.arccos((rho ** 2 + sv ** 2 - 1) / (2 * rho * sv))
        ip, im = (i + 1) % 3, (i - 1) % 3
        A = th[im] + ga[im]
        B = th[ip] - ga[ip]
        L = (B - A) % (2 * np.pi)
        cuts = np.concatenate([th - ga, th + ga])
        rel = (cuts - A) % (2 * np.pi)
        inside = ((rel > 1e-9) & (rel < L - 1e-9)).sum()
        s0 = 1 / np.sqrt(3)
        V0 = 4 * np.pi / 3 - 2 * np.arccos((rho ** 2 + s0 ** 2 - 1) / (2 * rho * s0))
        c = 2 * np.arcsin(1 / (2 * rho))
        ders = [f_dV(i, tt * v, v, rho) for tt in np.linspace(0, tmax, 6)]
        if inside or L < V0 - 1e-12 or not (L > c) or min(ders) <= 0:
            bad += 1
    print('validation: %d random (g, rho) re-checked in float, %d violations' % (npts, bad))
print('local lemma: t0 = %s, h = %s, FAILED = %d, time %.1fs' % (T0, H, FAILED, time.time() - t_start))
