# N2 certification: two rim-zone points p=(s,0), q=t(cos d, sin d), s,t in [r+,R], angular separation d in [d0, pi]
# always have a common point of C_p, C_q inside D_R.  Hence nested rim pairs have angular separation < d0.
# Inner crossing: |x_in|^2 = 1 + s t cos d - 2 h s t sin d / D,  D = |q-p|, h = sqrt(1 - D^2/4).
# (Derivation: |m|^2 + h^2 = 1 + p.q and |m.n| = |p x q|/D, m the midpoint, n the unit normal to q-p.)
# Also certifies, for a chosen rho, rigorous bounds on gamma(s,rho) over s in [r+,R] (cluster widths for case (c)).
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys, math, time
import numpy as np
from mpmath import iv, mpf
from ivlib import *

def inner_sq(S, T, Dl):
    c = iv.cos(Dl); sn = iv.sin(Dl)
    D2 = (S - T)**2 + 4*S*T*iv.sin(Dl/2)**2      # = |q-p|^2, written to stay >= 0 under interval evaluation
    h = iv.sqrt(1 - D2/4)
    return 1 + S*T*c - 2*h*S*T*sn/iv.sqrt(D2)

def float_inner(s, t, d):
    D2 = s*s + t*t - 2*s*t*np.cos(d); h = np.sqrt(1 - D2/4)
    return 1 + s*t*np.cos(d) - 2*h*s*t*np.sin(d)/np.sqrt(D2)

def max_nested_sep(R, n=400):
    """float estimate of the largest angular separation of a nested rim pair."""
    q = np.sqrt(4*R*R - 3); rp = (1 + q)/2
    s = np.linspace(rp, R, n); S, T = np.meshgrid(s, s, indexing='ij')
    best = 0
    for d in np.linspace(1e-4, 0.1, 4000):
        f = float_inner(S, T, d)
        if (f >= R*R).any(): best = d
    return best

def certify_nested(Rstr, d0, nd=200, s_lo_override=None, R2cross_override=None):
    R = iv.mpf(Rstr); R2lo = (R**2).a
    rm, rp = rpm_iv(Rstr)
    s_lo = float(rp.a) - 1e-12; s_hi = float(mpf(Rstr)) + 1e-12   # superset of the rim zone
    if s_lo_override is not None: s_lo = s_lo_override
    if R2cross_override is not None: R2lo = R2cross_override
    t0 = time.time()
    stack = [(s_lo, s_hi, s_lo, s_hi, d0 + (math.pi - d0)*i/nd, d0 + (math.pi - d0)*(i+1)/nd) for i in range(nd)]
    nb = 0; worst = -1
    while stack:
        a0, a1, b0, b1, e0, e1 = stack.pop(); nb += 1
        v = inner_sq(I(a0, a1), I(b0, b1), I(e0, e1))
        if v.b < R2lo:
            worst = max(worst, float(v.b)); continue
        if e1 - e0 < 1e-9: print("FAIL", a0, a1, b0, b1, e0, e1, v); return False
        # split the widest dimension (angles weighted x1, radii x1)
        w = [a1 - a0, b1 - b0, e1 - e0]; k = int(np.argmax(w))
        if k == 0: m = (a0+a1)/2; stack += [(a0, m, b0, b1, e0, e1), (m, a1, b0, b1, e0, e1)]
        elif k == 1: m = (b0+b1)/2; stack += [(a0, a1, b0, m, e0, e1), (a0, a1, m, b1, e0, e1)]
        else: m = (e0+e1)/2; stack += [(a0, a1, b0, b1, e0, m), (a0, a1, b0, b1, m, e1)]
    print("R=%s: CERTIFIED nested rim pairs have angular separation < %.6f deg (%d boxes, max |x_in|^2 = %.5f < R^2 = %.5f, %.1fs)"
          % (Rstr, math.degrees(d0), nb, worst, float(R2lo), time.time() - t0))
    return True

def gamma_range(Rstr, rho):
    rm, rp = rpm_iv(Rstr)
    g = gamma_bounds(rp.a, mpf(Rstr), rho)
    # monotone: gamma(s) decreasing in s, so gamma over [r+,R] is in [g(R), g(r+)] -- returned rigorously as (lo,hi)
    return g

if __name__ == "__main__":
    for Rstr in sys.argv[1:]:
        Rf = float(mpf(Rstr))
        est = max_nested_sep(Rf)
        print("R=%s float estimate: max nested separation ~ %.5f deg" % (Rstr, math.degrees(est)))
        d0 = math.ceil(math.degrees(est)*100 + 1)/100   # round up to 0.01 deg, plus 0.01
        certify_nested(Rstr, math.radians(d0))
        rm, rp = rpm_iv(Rstr)
        rho = float(rp.a) - 2e-7
        g = gamma_range(Rstr, rho)
        print("   rho=%.9f (< r+): gamma over rim zone in [%.5f, %.5f] deg, width W=%.5f deg; chord c(rho) <= %.5f deg"
              % (rho, math.degrees(g[0]), math.degrees(g[1]), math.degrees(g[1]-g[0]), math.degrees(chord_hi(rho))))
