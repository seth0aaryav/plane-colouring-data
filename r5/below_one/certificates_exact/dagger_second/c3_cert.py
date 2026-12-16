"""C3: independent certification of (dagger*) on (R*, R1], R1 = R* + 1e-3.
(dagger*): 360deg - c(r+) - 2 G(R; r+) > 0, G = max over T(R) = {1-R<=t<=r-, 0<=phi<=phimax(t)}
of g(t,phi) = arg(w_t+e(phi)) + gamma(|w_t+e(phi)|, r+),  w_t = (-t,0).
Decomposition (own):
 C1 [interval] dg/dphi > 0 on R in [R*,R1], t in [1-R1, r-(R*)], phi in [0,30deg]  (superset of T(R))
    => max over phi is on the boundary curve phi = phimax(t) = branch A (phi=L(t)) U branch B (phi=60-L(t)).
 C2 [analytic, checked here symbolically] branch A: x on dD_R, g = theta + gamma(R,r+), theta=arg x in [0,theta2],
    theta2 = asin(1/(2R)); t increasing in theta.  => g <= g(corner2) = c(R)/2 + gamma(R,r+).
 C3 [interval] branch B parametrised by the apex angle beta (apex a = R e(-beta) on dD_R, x = w + rot60(a-w)),
    beta in [theta2(R), beta1(R)], beta1 = acos(q/(2R)):
    C3a dgB/dbeta < 0 on [theta2(R1), 60deg];  C3c dgB/dbeta > 0 on [72deg, beta1(R*)];
    C3b margin 2pi - c(r+) - 2 gB > 0 on [60deg, 72deg].   (R in [R*,R1] throughout)
 C4 [exact + analytic] F1 = 2pi - 3c(r+), F2 = 2pi - c(r+) - c(R) - 2gamma(R,r+) vanish exactly at R*
    (Q(sqrt3) arithmetic) and are strictly increasing in R  => > 0 on (R*, R1].
Prints FAILED counts."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys, time
import sympy as sp, mpmath
from mpmath import iv, mpf
from c3_ival import compile_expr, certify_sign, PREC, iacos, iasin, lo, hi

T0 = time.time()
FAILED = {}
def report(name, ok, failed, worst=None, extra=""):
    FAILED[name] = failed
    w = "" if worst is None else f" min-lower-bound={mpmath.nstr(worst, 6)}"
    print(f"[{name}] boxes ok={ok} FAILED={failed}{w} {extra}", flush=True)

R, t, ph, beta = sp.symbols('R t phi beta', real=True)
s3 = sp.sqrt(3)
q = sp.sqrt(4*R**2 - 3); rho = (1 + q)/2
def cfun(r): return 2*sp.asin(1/(2*r))
def gamma_expr(s2, r):                       # gamma(s, r) with s^2 = s2
    return sp.acos((r**2 + s2 - 1)/(2*r*sp.sqrt(s2)))

# ---------- g(t, phi; R) ----------
X = sp.cos(ph) - t; Y = sp.sin(ph); S2 = 1 + t**2 - 2*t*sp.cos(ph)
assert sp.simplify(X**2 + Y**2 - S2) == 0
g = sp.atan(Y/X) + gamma_expr(S2, rho)       # X > 0 on the domain (checked below)
dg_dphi = sp.diff(g, ph)

# ---------- branch B in beta ----------
tb = -R*sp.cos(beta) + sp.sqrt(1 - R**2*sp.sin(beta)**2)
p1 = R*sp.cos(beta) + tb; p2 = -R*sp.sin(beta)
XB = -tb + p1/2 - s3/2*p2; YB = s3/2*p1 + p2/2
S2B = XB**2 + YB**2
gB = sp.atan(YB/XB) + gamma_expr(S2B, rho)
dgB = sp.diff(gB, beta)
MB = 2*sp.pi - cfun(rho) - 2*gB

# ---------- numeric constants as rigorous enclosures ----------
iv.prec = PREC
Rs_iv = iv.sqrt(iv.mpf(4)/3 - 1/iv.sqrt(3))
R1_iv = Rs_iv + iv.mpf('0.001')       # 0.001 is enclosed by iv
Rlo, Rhi = lo(Rs_iv), hi(R1_iv)           # superset [R*-, R1+]
deg = iv.pi/180
print("R* in", Rs_iv, " R1 in", R1_iv)

# ---------- C0: domain facts used by the formulas (X>0, acos args in (-1,1)) ----------
# X = cos(phi) - t >= cos(30deg) - r-(R*) > 0 on the C1 box
rm_star = (1 - iv.sqrt(4*Rs_iv**2 - 3))/2
t_lo = lo(1 - R1_iv); t_hi = hi(rm_star)
phi_hi = hi(iv.pi/6)
x_min = iv.cos(iv.mpf([0, phi_hi])) - iv.mpf([t_lo, t_hi])
print("[C0] X=cos(phi)-t on C1 box >=", mpmath.nstr(lo(x_min), 6), " (needs >0)")
FAILED['C0'] = 0 if lo(x_min) > 0 else 1

# ---------- C1 ----------
F1c = compile_expr(dg_dphi, [R, t, ph])
box = [(Rlo, Rhi), (t_lo, t_hi), (mpf(0), phi_hi)]
ok, fl, w = certify_sign(F1c, box, +1, scale=[1e-3, 0.3, 0.5])
report("C1 dg/dphi>0", ok, fl, w)

# ---------- C3 ----------
th2_lo = lo(iasin(1/(2*R1_iv)))                         # theta2(R) >= theta2(R1)
q_star = iv.sqrt(4*Rs_iv**2 - 3)
b1_hi = hi(iacos(q_star/(2*Rs_iv)))                     # beta1(R) <= beta1(R*)
bm1 = hi(60*deg); bm2 = lo(72*deg)                      # split points (any fixed mpf values)
print("beta ranges: theta2(R1)>=", mpmath.nstr(th2_lo*180/mpmath.pi, 8), "deg; beta1(R*)<=", mpmath.nstr(b1_hi*180/mpmath.pi, 8), "deg")
FdgB = compile_expr(dgB, [R, beta]); FMB = compile_expr(MB, [R, beta])
ok, fl, w = certify_sign(FdgB, [(Rlo, Rhi), (th2_lo, bm1)], -1, scale=[1e-3, 0.4])
report("C3a dgB/dbeta<0 on [theta2,60deg]", ok, fl, w)
ok, fl, w = certify_sign(FMB, [(Rlo, Rhi), (bm1, bm2)], +1, scale=[1e-3, 0.4])
report("C3b margin>0 on [60,72]deg", ok, fl, w, "(radians)")
ok, fl, w = certify_sign(FdgB, [(Rlo, Rhi), (bm2, b1_hi)], +1, scale=[1e-3, 0.4])
report("C3c dgB/dbeta>0 on [72deg,beta1]", ok, fl, w)
# XB > 0 on all beta boxes used (atan branch): check enclosure
FXB = compile_expr(XB, [R, beta])
ok, fl, w = certify_sign(FXB, [(Rlo, Rhi), (th2_lo, b1_hi)], +1, scale=[1e-3, 0.4])
report("C3x XB>0 (atan branch)", ok, fl, w)

# ---------- C2 & C4: symbolic facts ----------
s, r_, th = sp.symbols('s r theta', positive=True)
cg = (r_**2 + s**2 - 1)/(2*r_*s)
f_ds = sp.simplify(sp.diff(cg, s) - (s**2 - r_**2 + 1)/(2*r_*s**2))
f_dr = sp.simplify(sp.diff(cg, r_) - (r_**2 - s**2 + 1)/(2*r_**2*s))
tth = -R*sp.cos(th) + sp.sqrt(1 - R**2*sp.sin(th)**2)
f_dt = sp.simplify(sp.diff(tth, th) - R*sp.sin(th)*(1 - R*sp.cos(th)/sp.sqrt(1 - R**2*sp.sin(th)**2)))
# branch A: x = w_t + e(L(t)) with t = t(theta) equals R e(theta):  |R e(theta) - w_t|^2 = 1
f_brA = sp.simplify(sp.expand((R*sp.cos(th) + tth)**2 + (R*sp.sin(th))**2 - 1))
# branch B endpoints: beta=theta2 -> t=t_c and x = R e(theta2);  beta = beta1 -> t = r-, x=(r+,0)
th2 = sp.asin(1/(2*R)); tc = (s3 - sp.sqrt(4*R**2 - 1))/2
f_tc = sp.simplify(tb.subs(beta, th2) - tc)
xB2 = sp.simplify(XB.subs(beta, th2)); yB2 = sp.simplify(YB.subs(beta, th2))
f_x2 = sp.simplify(xB2 - sp.sqrt(4*R**2 - 1)/2); f_y2 = sp.simplify(yB2 - sp.Rational(1, 2))
b1 = sp.acos(q/(2*R)); rm = (1 - q)/2; rp = (1 + q)/2
f_t1 = sp.simplify(tb.subs(beta, b1) - rm)
f_x1 = sp.simplify(XB.subs(beta, b1) - rp); f_y1 = sp.simplify(YB.subs(beta, b1))
sym = dict(dcos_ds=f_ds, dcos_drho=f_dr, dt_dtheta=f_dt, branchA_on_circle=f_brA,
           t_at_theta2=f_tc, xB_at_theta2=f_x2, yB_at_theta2=f_y2, t_at_beta1=f_t1, xB_at_beta1=f_x1, yB_at_beta1=f_y1)
nbad = 0
for k, v in sym.items():
    z = (v == 0)
    if not z:   # numeric fallback at random R in range (sympy sometimes leaves sqrt-nests)
        vals = [abs(sp.N(v.subs({R: sp.Rational(8695, 10000) + sp.Rational(j, 20000), th: sp.Rational(1, 3)}), 40)) for j in range(3)]
        z = max(vals) < 1e-35
        tag = "(numeric 40-digit residual %.1e)" % max(vals)
    else: tag = "(exact)"
    nbad += (not z)
    print(f"[C2/C4 sym] {k}: {'OK' if z else 'FAIL'} {tag}")
FAILED['C2/C4 symbolic identities'] = nbad

# ---------- C4 exact corner zeros at R* in Q(sqrt3) ----------
Rs2 = sp.Rational(4, 3) - 1/s3
qs = sp.sqrt(4*Rs2 - 3)
e1 = sp.simplify(sp.sqrtdenest(qs) - (2/s3 - 1))        # q* = 2/sqrt3 - 1  => r+* = 1/sqrt3
e2 = sp.simplify(sp.sqrtdenest(sp.sqrt(4*Rs2 - 1)) - (2 - 1/s3))
# corner 2 point x2 = (sqrt(4R*^2-1)/2, 1/2), z = x2 - (1,0): |z|^2 = 1/3 and z = (1/sqrt3) e(120deg), cross(x2,z) > 0
x2 = sp.Matrix([(2 - 1/s3)/2, sp.Rational(1, 2)]); z = x2 - sp.Matrix([1, 0])
e3 = sp.simplify(z.dot(z) - sp.Rational(1, 3))
e4 = sp.simplify(z - (1/s3)*sp.Matrix([-sp.Rational(1, 2), s3/2]))
e5 = sp.simplify(x2.dot(x2) - Rs2)
cross = sp.simplify(x2[0]*z[1] - x2[1]*z[0])
ex_ok = (e1 == 0) and (e2 == 0) and (e3 == 0) and all(v == 0 for v in e4) and (e5 == 0) and cross.is_positive
# c(1/sqrt3) = 120deg: sin(60deg) = sqrt3/2 = 1/(2*(1/sqrt3))
e6 = sp.simplify(1/(2*(1/s3)) - sp.sin(sp.pi/3))
ex_ok = ex_ok and e6 == 0
print(f"[C4 exact] q*=2/sqrt3-1:{e1==0} sqrt(4R*^2-1)=2-1/sqrt3:{e2==0} |z|^2=1/3:{e3==0} z=(1/sqrt3)e(120):{all(v==0 for v in e4)} |x2|=R*:{e5==0} cross>0:{cross.is_positive} c(1/sqrt3)=120:{e6==0}")
print("   => at R*: g(corner2) = arg z = 120deg = c(r+*), so F2(R*) = 360-120-240 = 0;  F1(R*) = 360-3*120 = 0")
FAILED['C4 exact corner values'] = 0 if ex_ok else 1

# ---------- C4 monotonicity: redundant interval check of dF2/dR > 0 and dF1/dR > 0 ----------
F2 = 2*sp.pi - cfun(rho) - cfun(R) - 2*sp.acos((rho**2 + R**2 - 1)/(2*rho*R))
F1 = 2*sp.pi - 3*cfun(rho)
for nm, FF in [("dF1/dR", F1), ("dF2/dR", F2)]:
    Fd = compile_expr(sp.diff(FF, R), [R])
    ok, fl, w = certify_sign(Fd, [(Rlo, Rhi)], +1)
    report(f"C4 {nm}>0 (redundant)", ok, fl, w)
# corner values at R1 (information)
for nm, FF in [("F1", F1), ("F2", F2)]:
    v = compile_expr(FF, [R])([R1_iv]) * 180 / iv.pi
    print(f"[info] {nm}(R1) in [{mpmath.nstr(lo(v), 10)}, {mpmath.nstr(hi(v), 10)}] deg")

tot = sum(FAILED.values())
print("SUMMARY FAILED counts:", FAILED)
print("TOTAL FAILED =", tot, " time %.1fs" % (time.time() - T0))
print("(dagger*) on (R*, R1]:", "CERTIFIED" if tot == 0 else "NOT CERTIFIED")
if __name__ == "__main__": sys.exit(0 if tot == 0 else 1)
