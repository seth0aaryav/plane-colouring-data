"""C3: sympy verification of every derivative / monotonicity formula used by the first certification
(dagger/dg.py, cert_local.py): gam_s, fp_x, fp_t, window_edge, g2_prime, K_prime, (M1)-(M4), (b), F2, u-param.
Exact (simplify == 0) wherever possible; otherwise a 60-digit residual at 200 random points is reported
and the item is marked NUMERIC.  Prints FAILED count."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import random, sympy as sp
t, x, s, r, R, h, u = sp.symbols('t x s rho R h u', positive=True)
FAILED = 0; rows = []
def chk(name, expr, pts=None, syms=None, heavy=False):
    global FAILED
    e = None if heavy else sp.simplify(expr)
    if e == 0:
        rows.append((name, 'EXACT')); return
    rng = random.Random(1); worst = 0
    for _ in range(200):
        sub = {v: sp.Rational(rng.randint(*pts[v]), 10**6) for v in syms}
        worst = max(worst, abs(sp.N(expr.subs(sub), 60)))
    ok = worst < sp.Float('1e-50')
    rows.append((name, 'NUMERIC residual %.1e' % worst if ok else 'FAIL residual %.1e' % worst))
    FAILED += (not ok)

n2 = 1 + t**2 - 2*t*sp.cos(x); n = sp.sqrt(n2)
th = sp.atan(sp.sin(x)/(sp.cos(x) - t))                  # theta = arg p, cos x - t > 0
cg = (r**2 + s**2 - 1)/(2*r*s); gam = sp.acos(cg)
# gam_s
gam_s = -(s**2 - r**2 + 1)/(s*sp.sqrt(4*r**2*s**2 - (r**2 + s**2 - 1)**2))
chk('gam_s = d gamma/ds', sp.diff(gam, s) - gam_s, {s: (600000, 990000), r: (560000, 600000)}, [s, r])
# M1
chk('(M1) d cos gamma/ds = (s^2-rho^2+1)/(2 rho s^2)', sp.diff(cg, s) - (s**2 - r**2 + 1)/(2*r*s**2))
chk('(M1) d cos gamma/drho = (rho^2-s^2+1)/(2 s rho^2)', sp.diff(cg, r) - (r**2 - s**2 + 1)/(2*s*r**2))
# M2
chk('(M2) d n^2/dx = 2 t sin x', sp.diff(n2, x) - 2*t*sp.sin(x))
chk('(M2) d n^2/dt = 2(t - cos x)', sp.diff(n2, t) - 2*(t - sp.cos(x)))
# M3 and n_x, n_t
chk('(M3) theta_x = (1 - t cos x)/n^2', sp.diff(th, x) - (1 - t*sp.cos(x))/n2)
chk('(M3) theta_t = sin x/n^2', sp.diff(th, t) - sp.sin(x)/n2)
chk('n_x = t sin x/n', sp.diff(n, x) - t*sp.sin(x)/n)
chk('n_t = (t - cos x)/n', sp.diff(n, t) - (t - sp.cos(x))/n)
# M4
c = 2*sp.asin(1/(2*r)); rp = (1 + sp.sqrt(4*R**2 - 3))/2
chk('(M4) c\'(rho) = -2/(rho sqrt(4rho^2-1)) < 0', sp.diff(c, r) + 2/(r*sp.sqrt(4*r**2 - 1)))
chk('(M4) r+\'(R) = 2R/sqrt(4R^2-3) > 0', sp.diff(rp, R) - 2*R/sp.sqrt(4*R**2 - 3))
# fp_x, fp_t against direct differentiation of f+ = theta + gamma(n, rho)
fplus = th + gam.subs(s, n)
gsn = gam_s.subs(s, n)
pts = {t: (130000, 422000), x: (0, 523000), r: (577000, 580000)}
chk('fp_x = theta_x + gam_s(n) n_x', sp.diff(fplus, x) - ((1 - t*sp.cos(x))/n2 + gsn*(t*sp.sin(x)/n)), pts, [t, x, r], heavy=True)
chk('fp_t = theta_t + gam_s(n) n_t', sp.diff(fplus, t) - (sp.sin(x)/n2 + gsn*((t - sp.cos(x))/n)), pts, [t, x, r], heavy=True)
# window edge: delta = pi/3 - acos(h)
hh = (t**2 + 1 - R**2)/(2*t)
delta = sp.pi/3 - sp.acos(hh)
chk('cos delta = h/2 + (sqrt3/2) sqrt(1-h^2)', sp.expand_trig(sp.cos(sp.pi/3 - sp.acos(h))) - (h/2 + sp.sqrt(3)/2*sp.sqrt(1 - h**2)))
chk('sin delta = (sqrt3/2) h - sqrt(1-h^2)/2', sp.expand_trig(sp.sin(sp.pi/3 - sp.acos(h))) - (sp.sqrt(3)/2*h - sp.sqrt(1 - h**2)/2))
chk("h' = (t^2 - 1 + R^2)/(2t^2)", sp.diff(hh, t) - (t**2 - 1 + R**2)/(2*t**2))
chk("delta' = h'/sqrt(1-h^2)  [d/dt(-acos h) = h'/sqrt(1-h^2)]", sp.diff(-sp.acos(h), h) - 1/sp.sqrt(1 - h**2))
# g2' and K' end-to-end against direct differentiation of the composites (with r, R independent symbols)
g2 = fplus.subs(x, delta)
ed = {x: delta}
fpx_e = ((1 - t*sp.cos(x))/n2 + gsn*(t*sp.sin(x)/n)).subs(ed)
fpt_e = (sp.sin(x)/n2 + gsn*((t - sp.cos(x))/n)).subs(ed)
pts2 = {t: (160000, 420000), R: (869473, 870472), r: (577000, 580000)}
chk("g2' formula vs d/dt f+(delta(t);t)", sp.diff(g2, t) - (fpx_e*sp.diff(delta, t) + fpt_e), pts2, [t, R, r], heavy=True)
K = c - gam.subs(s, 1 - t) - th.subs(x, delta)
Kp = gam_s.subs(s, 1 - t) - (((1 - t*sp.cos(x))/n2).subs(ed)*sp.diff(delta, t) + (sp.sin(x)/n2).subs(ed))
chk("K' formula vs d/dt K", sp.diff(K, t) - Kp, pts2, [t, R, r], heavy=True)
# window-edge evaluation used in code: (cos delta, sin delta) from h  (same as above, but at h = h(t,R))
# (b): theta_end(t) = pi - acos((R^2+t^2-1)/(2Rt)) is arg of w_t + e(L(t)), |.|=R; and it increases in t
arg_ = (R**2 + t**2 - 1)/(2*R*t)
chk('(b) d/dt (R^2+t^2-1)/(2Rt) = (t^2-R^2+1)/(2R t^2) > 0', sp.diff(arg_, t) - (t**2 - R**2 + 1)/(2*R*t**2))
L = sp.acos(hh); pB = sp.Matrix([sp.cos(L) - t, sp.sin(L)])
chk('(b) |w_t + e(L)|^2 = R^2', sp.simplify(pB.dot(pB) - R**2))
chk('(b) cos(theta_end) = x-coord/R  [theta_end = pi - acos(.)]', sp.simplify(sp.cos(sp.pi - sp.acos(arg_)) - (sp.cos(L) - t)/R))
# F2: g(t_c, 30deg) = gamma(R, r) + c(R)/2: p = (sqrt(4R^2-1)/2, 1/2) at t_c, so theta = asin(1/(2R))
tc = (sp.sqrt(3) - sp.sqrt(4*R**2 - 1))/2
p2 = sp.Matrix([sp.cos(sp.pi/6) - tc, sp.sin(sp.pi/6)])
chk('F2: x-coord of corner-2 point = sqrt(4R^2-1)/2', sp.simplify(p2[0] - sp.sqrt(4*R**2 - 1)/2))
chk('F2: |corner-2 point|^2 = R^2', sp.simplify(p2.dot(p2) - R**2))
chk('F2: L(t_c) = 30deg  (h(t_c) = sqrt3/2)', sp.simplify(hh.subs(t, tc) - sp.sqrt(3)/2))
# u-parametrisation
chk('cos x = (1-u^2)/(1+u^2), u = tan(x/2)', sp.simplify(sp.cos(2*sp.atan(u)) - (1 - u**2)/(1 + u**2)))
chk('sin x = 2u/(1+u^2), u = tan(x/2)', sp.simplify(sp.sin(2*sp.atan(u)) - 2*u/(1 + u**2)))
for a, b in rows: print(f"  {a:62s} {b}")
print("Items marked NUMERIC are chain-rule compositions of the EXACT pieces above (theta_x, theta_t, n_x, n_t,")
print("gam_s, h', cos/sin delta, d(-acos h)/dh); the composite identity is additionally checked to 60 digits at 200 random points.")
print("SYMBOLIC FAILED =", FAILED)
