"""
n2_cert.py -- C2 certificate of N2 and of the cluster bounds, uniformly in R in (R_T, R_up].

(I2)  For p = (s,0), q = t(cos d, sin d), s,t in [R*, R_up], d in [d0, pi], d0 = atan(49/1000):
      the inner intersection point x of the unit circles C_p, C_q satisfies |x|^2 < R_T^2.
      |x|^2 = 1 + p.q - |p x q| sqrt(4/|p-q|^2 - 1)   (derived: x = m +- h n, |m|^2+h^2 = 1+p.q,
      |m.n| = |p x q|/|p-q|, 2h/|p-q| = sqrt(4/|p-q|^2-1)).
      Hence every pair of rim points (for any R in (R_T,R_up]) with angular separation >= d0 has
      C_p and C_q meeting inside D_{R_T} subset D_R, i.e. nested pairs have separation < d0.
      Directions are parametrised trig-free: (cos d, sin d) = v/|v|, v = (1,y), y in [49/1000,1]
      (d in [d0,45deg]); v = (x,1), x in [-1,1] (d in [45,135]); v = (-1,y), y in [0,1] (d in [135,180]).
(I3)  At a dyadic rho0 in (1/2, R*):
      W = gamma(R*,rho0) - gamma(R_up,rho0),
      (a) two nested pairs:  pi/2 - d0 - W - c(rho0) > 0,
      (b) one family (angles in an arc of length <= 3 d0):  2pi - 2 gamma(R*,rho0) - 3 d0 - c(rho0) > 0.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys
import time
from fractions import Fraction
import numpy as np
from fxiv import Iv, ONE, PI, PI2, TWO_PI, atan
from geom import RSTAR, RUP, RT2, fRSTAR, fRT, gamma_range, chord_hi, rho_below_rstar

t_start = time.time()
TAU0 = Fraction(49, 1000)
NEG = '--tau' in sys.argv            # negative control with a smaller threshold
if NEG:
    TAU0 = Fraction(sys.argv[sys.argv.index('--tau') + 1])
VALIDATE = '--validate' in sys.argv
rng = np.random.default_rng(11)
val_pts = 0
val_bad = 0
MAXBOX = 400000 if NEG else 10 ** 7
D0 = atan(Iv.q(TAU0))
T_LO = RSTAR.lo
T_HI = RUP.hi
FAILED = []
stats = dict(ok=0, split=0)
min_margin = None
min_box = None


def E_iv(S, T, VX, VY):
    nv = (VX.sqr() + VY.sqr()).sqrt()
    c = VX / nv
    sn = VY / nv
    st = S * T
    D2 = S.sqr() + T.sqr() - st * c * 2
    root = ((4 / D2) - 1).sqrt()
    return 1 + st * c - st * sn * root


def fE(s, t, vx, vy):
    nv = np.hypot(vx, vy)
    c, sn = vx / nv, vy / nv
    D2 = s * s + t * t - 2 * s * t * c
    return 1 + s * t * c - s * t * sn * np.sqrt(4 / D2 - 1)


def vbox(piece, wlo, whi):
    W = Iv.q(wlo).hull(Iv.q(whi))
    if piece == 'A':
        return Iv.q(1), W
    if piece == 'B':
        return W, Iv.q(1)
    return Iv.q(-1), W


def fv(piece, w):
    return {'A': (1.0, w), 'B': (w, 1.0), 'C': (-1.0, w)}[piece]


stack = []
for piece, lo, hi, n in (('A', TAU0, Fraction(1), 16), ('B', Fraction(-1), Fraction(1), 16),
                         ('C', Fraction(0), Fraction(1), 8)):
    for k in range(n):
        stack.append((piece, lo + (hi - lo) * k / n, lo + (hi - lo) * (k + 1) / n, (T_LO, T_HI), (T_LO, T_HI), 0))
while stack:
    piece, wlo, whi, Sb, Tb, depth = stack.pop()
    VX, VY = vbox(piece, wlo, whi)
    S = Iv(*Sb)
    T = Iv(*Tb)
    try:
        E = E_iv(S, T, VX, VY)
        ok = E.hi < RT2.lo
    except (ValueError, ZeroDivisionError):
        ok = False
    if ok:
        stats['ok'] += 1
        if VALIDATE:
            for _ in range(4):
                ss = rng.uniform(Sb[0], Sb[1]) / ONE
                tt = rng.uniform(Tb[0], Tb[1]) / ONE
                vx, vy = fv(piece, rng.uniform(float(wlo), float(whi)))
                val_pts += 1
                if not fE(ss, tt, vx, vy) < fRT ** 2:
                    val_bad += 1
        mg = (RT2.lo - E.hi) / ONE
        if min_margin is None or mg < min_margin:
            min_margin = mg
            min_box = (piece, float(wlo), float(whi), Sb[0] / ONE, Sb[1] / ONE, Tb[0] / ONE, Tb[1] / ONE)
        continue
    if depth >= 40 or stats['ok'] + stats['split'] > MAXBOX:
        FAILED.append((piece, float(wlo), float(whi), Sb, Tb))
        continue
    stats['split'] += 1
    # choose the coordinate with largest estimated variation (float, heuristic only)
    sc, tc, wc = (Sb[0] + Sb[1]) / 2 / ONE, (Tb[0] + Tb[1]) / 2 / ONE, float(wlo + whi) / 2
    vx, vy = fv(piece, wc)
    e0 = fE(sc, tc, vx, vy)
    hs, ht, hw = (Sb[1] - Sb[0]) / ONE, (Tb[1] - Tb[0]) / ONE, float(whi - wlo)
    vs = abs(fE(sc + hs / 2, tc, vx, vy) - fE(sc - hs / 2, tc, vx, vy))
    vt = abs(fE(sc, tc + ht / 2, vx, vy) - fE(sc, tc - ht / 2, vx, vy))
    vxa, vya = fv(piece, wc + hw / 2)
    vxb, vyb = fv(piece, wc - hw / 2)
    vw = abs(fE(sc, tc, vxa, vya) - fE(sc, tc, vxb, vyb))
    k = int(np.argmax([vs, vt, vw]))
    if k == 0:
        m = (Sb[0] + Sb[1]) // 2
        stack += [(piece, wlo, whi, (Sb[0], m), Tb, depth + 1), (piece, wlo, whi, (m, Sb[1]), Tb, depth + 1)]
    elif k == 1:
        m = (Tb[0] + Tb[1]) // 2
        stack += [(piece, wlo, whi, Sb, (Tb[0], m), depth + 1), (piece, wlo, whi, Sb, (m, Tb[1]), depth + 1)]
    else:
        m = (wlo + whi) / 2
        stack += [(piece, wlo, m, Sb, Tb, depth + 1), (piece, m, whi, Sb, Tb, depth + 1)]

print('(I2) N2 uniform: d0 = atan(%s) in [%.6f, %.6f] deg' % (TAU0, np.degrees(D0.flo()), np.degrees(D0.fhi())))
print('     certified boxes %d, splits %d, FAILED %d; smallest margin R_T^2 - |x_in|^2 >= %.3e at %s'
      % (stats['ok'], stats['split'], len(FAILED), min_margin, min_box))

# ---------------- (I3) cluster bounds ----------------
rho0 = rho_below_rstar(fRSTAR - 1e-7)
G = gamma_range(Iv(T_LO, T_HI), rho0)          # [gamma(R_up,rho0), gamma(R*,rho0)] enclosure
W = Iv.q(0) + Iv(0, G.hi - G.lo)               # W <= G.hi - G.lo
c0 = Iv(0, chord_hi(rho0))
a_marg = PI2 - D0 - Iv(G.hi - G.lo, G.hi - G.lo) - Iv(chord_hi(rho0), chord_hi(rho0))
b_marg = TWO_PI - Iv(2 * G.hi, 2 * G.hi) - D0 * 3 - Iv(chord_hi(rho0), chord_hi(rho0))
if VALIDATE:
    print('     validation: %d sampled (s,t,d) re-checked in float, %d violations' % (val_pts, val_bad))
if NEG:
    print('     NEGATIVE CONTROL with tau0 = %s: failures expected' % TAU0)
print('(I3) rho0 = %.13f (< R* = %.13f)' % (rho0.lo / ONE, fRSTAR))
print('     gamma range on rim [%.5f, %.5f] deg, W <= %.5f deg, c(rho0) <= %.5f deg'
      % (np.degrees(G.flo()), np.degrees(G.fhi()), np.degrees((G.hi - G.lo) / ONE), np.degrees(chord_hi(rho0) / ONE)))
print('     (a) two nested pairs: 90 - d0 - W - c >= %.4f deg  -> %s' % (np.degrees(a_marg.lo / ONE), a_marg.lo > 0))
print('     (b) single family:   360 - 2 gmax - 3 d0 - c >= %.4f deg  -> %s' % (np.degrees(b_marg.lo / ONE), b_marg.lo > 0))
nf = len(FAILED) + (0 if a_marg.lo > 0 else 1) + (0 if b_marg.lo > 0 else 1)
print('FAILED = %d   time %.1fs' % (nf, time.time() - t_start))
