# N1 certification (case (b)): for every unit triangle T (all vertices in D_R, at least one in A_R) and every q with
# r+ <= |q| <= R, some vertex circle C_{p_i} meets C_q at a point x with |x| < R.
# Inner crossing of C_p and C_q:  |x_in|^2 = 1 + p.q - 2 h |p x q| / D,  D = |q - p|,  h = sqrt(1 - D^2/4).
# Triangle orientation fixed (rotation invariance), centre g over [-0.62,0.62]^2; q = s(cos f, sin f), f in [0, 2pi).
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys, math, time
import numpy as np
from mpmath import iv, mpf
from ivlib import *

V = [(iv.mpf(0), INV_SQRT3), (iv.mpf(-0.5), -INV_SQRT3/2), (iv.mpf(0.5), -INV_SQRT3/2)]

def ivabs(x):
    if x.a >= 0: return x
    if x.b <= 0: return -x
    return iv.mpf([0, max(-x.a, x.b)])

def check_box(b, D):
    x0, x1, y0, y1, s0, s1, f0, f1 = b
    Gx = I(x0, x1); Gy = I(y0, y1)
    S = I(s0, s1); F = I(f0, f1)
    qx = S*iv.cos(F); qy = S*iv.sin(F)
    anyA = False; best = None
    P = []
    for k in range(3):
        px = Gx + V[k][0]; py = Gy + V[k][1]
        s2 = px**2 + py**2
        if s2.a >= D['R2hi']: return 'EXCL', None
        sk = iv.sqrt(s2) if s2.a > 0 else iv.mpf([0, iv.sqrt(iv.mpf(s2.b)).b])
        if not (sk.b <= D['rm'].a or sk.a >= D['rp'].b): anyA = True
        P.append((px, py))
    if not anyA: return 'EXCL', None
    for kk, (px, py) in enumerate(P):
        dx = qx - px; dy = qy - py
        D2 = dx**2 + dy**2
        if D2.a <= 1e-12 or D2.b >= 4: continue
        h = iv.sqrt(1 - D2/4)
        v = 1 + (px*qx + py*qy) - 2*h*ivabs(px*qy - py*qx)/iv.sqrt(D2)
        if v.b < D['R2lo']:
            return 'CERT', (float(v.b), kk)
    return 'UNK', None

def certify(Rstr, hg=0.08, nf=36, L=0.62, witnesses=None, s0_override=None, R2cross_override=None):
    R = iv.mpf(Rstr); rm, rp = rpm_iv(Rstr)
    D = dict(R2hi=(R**2).b, R2lo=(R**2).a, rm=rm, rp=rp)
    s0 = float(rp.a) - 1e-12; s1 = float(mpf(Rstr)) + 1e-12
    if s0_override is not None: s0 = s0_override
    if R2cross_override is not None: D['R2lo'] = R2cross_override
    print("   N1 domain: triangles at R=%s, q radius in [%.10f, %.10f], crossing required in |x|^2 < %.12f" % (Rstr, s0, s1, float(D['R2lo'])))
    n = int(round(2*L/hg))
    stack = []
    for i in range(n):
        for j in range(n):
            for k in range(nf):
                stack.append((-L+i*hg, -L+(i+1)*hg, -L+j*hg, -L+(j+1)*hg, s0, s1, 2*math.pi*k/nf, 2*math.pi*(k+1)/nf))
    t0 = time.time(); st = dict(CERT=0, EXCL=0, split=0); worst = -1; fails = []
    while stack:
        b = stack.pop()
        r, v = check_box(b, D)
        if r == 'CERT':
            st['CERT'] += 1; worst = max(worst, v[0])
            if witnesses is not None: witnesses.append((b, v[1]))
            continue
        if r == 'EXCL': st['EXCL'] += 1; continue
        x0, x1, y0, y1, a0, a1, f0, f1 = b
        if x1 - x0 < 1e-5: fails.append(b); continue
        st['split'] += 1
        # split: g dims and f dim (f weighted by radius ~0.9), s dim rarely
        w = [x1-x0, y1-y0, (a1-a0)*1.0, (f1-f0)*0.9]
        k = int(np.argmax(w))
        if k == 0: m = (x0+x1)/2; stack += [(x0, m, y0, y1, a0, a1, f0, f1), (m, x1, y0, y1, a0, a1, f0, f1)]
        elif k == 1: m = (y0+y1)/2; stack += [(x0, x1, y0, m, a0, a1, f0, f1), (x0, x1, m, y1, a0, a1, f0, f1)]
        elif k == 2: m = (a0+a1)/2; stack += [(x0, x1, y0, y1, a0, m, f0, f1), (x0, x1, y0, y1, m, a1, f0, f1)]
        else: m = (f0+f1)/2; stack += [(x0, x1, y0, y1, a0, a1, f0, m), (x0, x1, y0, y1, a0, a1, m, f1)]
    print("R=%s: N1 boxes certified %d, excluded %d, splits %d, FAILED %d, %.1fs; worst certified |x_in|^2 <= %.5f (|x_in| <= %.4f, R=%s)"
          % (Rstr, st['CERT'], st['EXCL'], st['split'], len(fails), time.time()-t0, worst, math.sqrt(worst), Rstr))
    if fails: print("   failed boxes:", fails[:10])
    return fails

if __name__ == "__main__":
    for Rstr in sys.argv[1:]:
        certify(Rstr); sys.stdout.flush()
