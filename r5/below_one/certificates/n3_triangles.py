# Certification of N3 for cases (a),(b): every unit equilateral triangle T with all vertices in D_R and at least one
# vertex in A_R = {r- < |x| < r+} admits rho in (max(r-,1/2), r+) and an arc of |x| = rho, longer than the unit-chord
# angle c(rho), that meets none of the unit circles about the vertices.
# Rotation invariance: the triangle orientation is fixed (vertex directions 90,210,330 deg about its centre g) and g
# ranges over the whole square [-0.62,0.62]^2 (no further symmetry reduction).  Boxes are excluded only when every
# configuration in them violates the domain conditions.  Interval arithmetic: mpmath.iv (see ivlib.py).
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys, math, time
import numpy as np
from mpmath import iv, mpf
from ivlib import *
import common

def setup(Rstr):
    R = iv.mpf(Rstr); rm, rp = rpm_iv(Rstr)
    return dict(R=R, R2hi=(R**2).b, rm=rm, rp=rp, Rf=float(mpf(Rstr)))

V = [(iv.mpf(0), INV_SQRT3), (iv.mpf(-0.5), -INV_SQRT3/2), (iv.mpf(0.5), -INV_SQRT3/2)]
Vf = [(0.0, 1/math.sqrt(3)), (-0.5, -0.5/math.sqrt(3)), (0.5, -0.5/math.sqrt(3))]

def box_data(x0, x1, y0, y1, D):
    Gx = I(x0, x1); Gy = I(y0, y1)
    cx = 0.5*(x0 + x1); cy = 0.5*(y0 + y1)
    verts = []
    excl_out = False; anyA = False
    PS = []
    for k in range(3):
        px = Gx + V[k][0]; py = Gy + V[k][1]
        s2 = px**2 + py**2
        if s2.a >= D['R2hi']: return 'EXCL', None        # some vertex outside D_R for every g in the box
        PS.append((px, py, s2))
    for k in range(3):
        px, py, s2 = PS[k]
        if s2.a <= 0: return 'BAD', None
        s = iv.sqrt(s2)
        if not (s.b <= D['rm'].a or s.a >= D['rp'].b): anyA = True
        # angle with a reference direction from the centre (float, treated as exact)
        fx = cx + Vf[k][0]; fy = cy + Vf[k][1]
        ar = math.atan2(fy, fx)
        ca = iv.cos(iv.mpf(ar)); sa = iv.sin(iv.mpf(ar))
        dot = px*ca + py*sa; crs = -px*sa + py*ca
        if dot.a <= 0: return 'BAD', None
        dal = iv.atan2(crs, dot)
        verts.append((ar + lo(dal), ar + hi(dal), s.a, s.b))
    if excl_out or not anyA: return 'EXCL', None
    return 'OK', verts

def try_rho(verts, rho, witness=False):
    ints = []
    for (al, ah, s0, s1) in verts:
        g = gamma_bounds(s0, s1, rho)
        ints += cut_intervals(al, ah, g)
    L, a, b = free_arc_witness(ints)
    m = L - chord_hi(rho)
    return (m, a, b) if witness else m

def rho_ok(rho, D):
    return rho > 0.5 and rho > D['rm'].b and rho < D['rp'].a and rho <= D.get('rho_cap', 9)

def certify(Rstr, h0=0.04, hmin=2e-6, L=0.62, log=None, witnesses=None, rho_max=None, skip_eps=None):
    D = setup(Rstr); Rf = D['Rf']
    rp_safe = float(D['rp'].a) - 2e-7          # exact float strictly below r+
    if rho_max is not None:
        rp_safe = min(rp_safe, rho_max)
        D['rho_cap'] = rho_max
    stack = []
    n = int(round(2*L/h0))
    for i in range(n):
        for j in range(n):
            stack.append((-L + i*h0, -L + (i+1)*h0, -L + j*h0, -L + (j+1)*h0))
    stats = dict(cert=0, excl=0, split=0, fail=0); worst = (9, None); fails = []
    t0 = time.time()
    while stack:
        x0, x1, y0, y1 = stack.pop()
        if skip_eps is not None and max(abs(x0), abs(x1))**2 + max(abs(y0), abs(y1))**2 <= skip_eps**2:
            stats['skipped'] = stats.get('skipped', 0) + 1; continue     # inside the disk |g| <= eps (local lemma)
        st, verts = box_data(x0, x1, y0, y1, D)
        if st == 'EXCL': stats['excl'] += 1; continue
        done = False
        if st == 'OK':
            # candidate rho from a float scan at the box centre
            g = np.array([[0.5*(x0+x1), 0.5*(y0+y1)]])
            P = common.tri_fixed(g)
            _, rb = common.margin_best(P, Rf, nrho=300, return_rho=True)
            r0 = min(float(rb[0]), rp_safe)
            cands = [r0, rp_safe, r0 - 1e-3, r0 + 1e-3, 0.80, 0.70, 0.60]
            for rho in cands:
                if not rho_ok(rho, D): continue
                m, wa, wb = try_rho(verts, rho, witness=True)
                if m > 0:
                    stats['cert'] += 1; done = True
                    if witnesses is not None: witnesses.append(((x0, x1, y0, y1), rho, wa, wb))
                    if m < worst[0]: worst = (m, (x0, x1, y0, y1, rho))
                    break
        if done: continue
        if x1 - x0 < hmin:
            stats['fail'] += 1; fails.append((x0, x1, y0, y1)); continue
        stats['split'] += 1
        xm = 0.5*(x0 + x1); ym = 0.5*(y0 + y1)
        stack += [(x0, xm, y0, ym), (xm, x1, y0, ym), (x0, xm, ym, y1), (xm, x1, ym, y1)]
    print("R=%s: certified boxes %d, excluded %d, splits %d, FAILED %d, skipped(local disk) %d, time %.1fs" % (Rstr, stats['cert'], stats['excl'],
          stats['split'], stats['fail'], stats.get('skipped', 0), time.time() - t0))
    if worst[1] is not None:
        print("   smallest certified margin %.6f deg on box %s" % (math.degrees(worst[0]), worst[1]))
    if fails: print("   failed boxes (first 10):", fails[:10])
    return stats, worst, fails

if __name__ == "__main__":
    for Rstr in sys.argv[1:]:
        certify(Rstr)
        sys.stdout.flush()
