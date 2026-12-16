"""C3 negative controls + calibration + float cross-checks.  Each NEG item must report FAILED > 0;
each CAL item must report FAILED = 0 (shows the enclosures are tight enough to be meaningful)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys, math, numpy as np, sympy as sp, mpmath
from mpmath import iv, mpf
from c3_ival import compile_expr, certify_sign, lo, hi, iasin, iacos
import c3_cert as C            # re-uses the expressions (runs the certificate once, silently below)
R, t, ph, beta = C.R, C.t, C.ph, C.beta
Rs_iv, R1_iv = C.Rs_iv, C.R1_iv
deg = iv.pi/180
res = []
def run(name, F, box, sign, thr, expect_fail, scale):
    G = (lambda v: F(v) - thr) if sign > 0 else (lambda v: F(v) - thr)
    ok, fl, w = certify_sign(G, box, sign, maxdepth=16, maxboxes=6000, scale=scale)
    good = (fl > 0) if expect_fail else (fl == 0)
    res.append((name, 'NEG' if expect_fail else 'CAL', ok, fl, good))
    print(f"[{'NEG' if expect_fail else 'CAL'}] {name}: ok={ok} FAILED={fl} -> {'as expected' if good else 'UNEXPECTED'}", flush=True)

F1c = compile_expr(C.dg_dphi, [R, t, ph]); FdgB = compile_expr(C.dgB, [R, beta]); FMB = compile_expr(C.MB, [R, beta])
F2e = compile_expr(C.F2, [R])
Rbox = (C.Rlo, C.Rhi)
box1 = [Rbox, (C.t_lo, C.t_hi), (mpf(0), C.phi_hi)]
run("dg/dphi > 0.75 on C1 box (true min ~0.707)", F1c, box1, +1, iv.mpf('0.75'), True, [1e-3, .3, .5])
run("dg/dphi > 0.6 on C1 box", F1c, box1, +1, iv.mpf('0.6'), False, [1e-3, .3, .5])
run("dgB/dbeta < 0 on [theta2, 70deg] (sign change ~66.6-67.2deg)", FdgB, [Rbox, (C.th2_lo, hi(70*deg))], -1, 0, True, [1e-3, .4])
run("dgB/dbeta > 0 on [64deg, beta1]", FdgB, [Rbox, (lo(64*deg), C.b1_hi)], +1, 0, True, [1e-3, .4])
run("margin > 0.45 rad on [60,72]deg (true min ~0.4257)", FMB, [Rbox, (C.bm1, C.bm2)], +1, iv.mpf('0.45'), True, [1e-3, .4])
run("margin > 0.40 rad on [60,72]deg", FMB, [Rbox, (C.bm1, C.bm2)], +1, iv.mpf('0.40'), False, [1e-3, .4])
Rbelow = (lo(Rs_iv - iv.mpf('0.001')), lo(Rs_iv - iv.mpf('0.00001')))
run("F2(R) > 0 for R in [R*-1e-3, R*-1e-5] (false: F2<0 below R*)", F2e, [Rbelow], +1, 0, True, [1e-3])
run("F2(R) > 0.5deg for R in [R*, R1] (false near R*)", F2e, [Rbox], +1, iv.mpf('0.5')*deg, True, [1e-3])
run("margin > 0 on branch B near corner 2, R in [R*-1e-3, R*-1e-5]", FMB,
    [Rbelow, (lo(iasin(1/(2*(Rs_iv)))), hi(iasin(1/(2*(Rs_iv - iv.mpf('0.001'))))) )], +1, 0, True, [1e-3, .01])
run("F2(R) > 0 for R in [R*+1e-6, R1] (true)", F2e, [(hi(Rs_iv + iv.mpf('1e-6')), C.Rhi)], +1, 0, False, [1e-3])

# ---- float cross-checks (not part of the proof) ----
def gnp(tt, pp, RR):
    q = np.sqrt(4*RR*RR - 3); rho = (1 + q)/2
    X = np.cos(pp) - tt; Y = np.sin(pp); s = np.sqrt(X*X + Y*Y)
    return np.arctan2(Y, X) + np.arccos((rho*rho + s*s - 1)/(2*rho*s))
rng = np.random.default_rng(3); worst = 0
Rs = float(mpmath.sqrt(mpf(4)/3 - 1/mpmath.sqrt(3)))
for _ in range(300):
    RR = Rs + rng.uniform(0, 1e-3); tt = rng.uniform(1 - RR, (1 - math.sqrt(4*RR*RR - 3))/2); pp = rng.uniform(0, math.pi/6)
    v = F1c([iv.mpf(RR), iv.mpf(tt), iv.mpf(pp)]); hstep = 1e-6
    fd = (gnp(tt, pp + hstep, RR) - gnp(tt, pp - hstep, RR))/(2*hstep)
    worst = max(worst, abs(float(mpmath.mpf(lo(v))) - fd))
print(f"[XCHK] point-interval dg/dphi vs float central difference, 300 pts: max |diff| = {worst:.2e}")
xbad = worst > 1e-6
for dR in [1e-6, 1e-5, 1e-4, 1e-3]:
    RR = Rs + dR; q = math.sqrt(4*RR*RR - 3); rp = (1 + q)/2; rm = (1 - q)/2; c = 2*math.asin(1/(2*rp))
    T = np.linspace(1 - RR, rm, 1501)[:, None]; U = np.linspace(0, 1, 1501)[None, :]
    hv = (T*T + 1 - RR*RR)/(2*T); Lv = np.arccos(np.clip(hv, -1, 1)); pm = np.minimum(Lv, math.pi/3 - Lv)
    P = U*pm
    M = (2*math.pi - c - 2*gnp(T, P, RR))*180/math.pi
    F2 = (2*math.pi - c - 2*math.asin(1/(2*RR)) - 2*math.acos((rp*rp + RR*RR - 1)/(2*rp*RR)))*180/math.pi
    F1 = (2*math.pi - 3*c)*180/math.pi
    i = np.unravel_index(np.argmin(M), M.shape)
    print(f"[XCHK] R-R*={dR:g}: grid min margin {M.min():.6f} deg at t={T[i[0],0]:.5f}, phi={P[i]*180/math.pi:.3f}; F2={F2:.6f} F1={F1:.6f}  (min>=min(F1,F2)-1e-9: {M.min() >= min(F1,F2) - 1e-9})")
    xbad |= M.min() < min(F1, F2) - 1e-9
nfail = sum(1 for r_ in res if not r_[4]) + int(xbad)
print("NEGATIVE-CONTROL SUITE: items not behaving as expected (FAILED) =", nfail)
