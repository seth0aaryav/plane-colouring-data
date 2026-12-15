"""Boundary-based check of the three-circle colouring for any triangle placement (centre c, rotation t) in D_R.
Regions: R0 inside all three unit circles C_i about the vertices; V_x inside C_x only; E_x inside the other two, outside
C_x; colour x = V_x u E_x. Diameters and distances of regions are attained on their boundaries, which consist of arcs of
the rim |z| = R and of the C_i; we sample those arcs densely. Valid iff: rim fully covered (no point outside all C_i),
every part has diameter <= 1, and V_x, E_x are at distance >= 1. Margin = min over these slacks (positive = valid).
Then: for each R, maximise the margin over placements (random search + Nelder-Mead); report the best."""
import math, sys
import numpy as np
from scipy.optimize import minimize
S3 = math.sqrt(3); M = 6000
TH = np.linspace(0, 2*np.pi, M, endpoint=False)
def verts(c, t):
    return c + (1/S3)*np.exp(1j*(t + np.array([np.pi/2, np.pi/2 + 2*np.pi/3, np.pi/2 + 4*np.pi/3])))
def margin(R, c, t):
    V = verts(c, t)
    rim = R*np.exp(1j*TH)
    circ = [v + np.exp(1j*TH) for v in V]
    curves = [rim] + circ
    pts = np.concatenate(curves)
    lab = np.concatenate([np.full(M, -1)] + [np.full(M, i) for i in range(3)])
    d = np.abs(pts[:, None] - V[None, :])                    # distances to the vertices
    inD = np.abs(pts) <= R + 1e-12
    # coverage of the rim
    if (d[:M] >= 1 - 1e-12).all(axis=1).any(): return -1.0
    worst = 1e9
    tol = 1e-9
    for x in range(3):
        y, z = [i for i in range(3) if i != x]
        # boundary of V_x: points (on rim or circles) in closure: |.-v_x| <= 1, |.-v_y| >= 1, |.-v_z| >= 1, inside D
        bV = pts[inD & (d[:, x] <= 1 + tol) & (d[:, y] >= 1 - tol) & (d[:, z] >= 1 - tol)]
        bE = pts[inD & (d[:, x] >= 1 - tol) & (d[:, y] <= 1 + tol) & (d[:, z] <= 1 + tol)]
        for b in (bV, bE):
            if len(b) > 1:
                s = b[:: max(1, len(b)//3000)]
                worst = min(worst, 1 - np.abs(s[:, None] - s[None, :]).max())
        if len(bV) and len(bE):
            a = bV[:: max(1, len(bV)//3000)]; b = bE[:: max(1, len(bE)//3000)]
            worst = min(worst, np.abs(a[:, None] - b[None, :]).min() - 1)
    return worst
def best_for(R, rng, starts=12):
    best = (margin(R, 0j, 0.0), (0.0, 0.0, 0.0))
    f = lambda p: -margin(R, complex(p[0], p[1]), p[2])
    for s in range(starts):
        p0 = np.array([0.0, 0.0, 0.0]) if s == 0 else np.array([*rng.normal(0, 0.02, 2), rng.uniform(-0.3, 0.3)])
        r = minimize(f, p0, method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-8, maxiter=400))
        if -r.fun > best[0]: best = (-r.fun, tuple(r.x))
    return best
if __name__ == '__main__':
    rng = np.random.default_rng(7)
    Rstar = math.sqrt(4/3 - 1/math.sqrt(3))
    print(f"R* = {Rstar:.10f}; centred margins:", flush=True)
    for R in (Rstar - 0.001, Rstar, Rstar + 0.001):
        print(f"  R={R:.6f} centred margin {margin(R, 0j, 0.0):+.6f}", flush=True)
    for R in (Rstar - 0.002, Rstar + 0.0005, Rstar + 0.002, Rstar + 0.005, 0.88):
        m, p = best_for(R, rng)
        print(f"R={R:.6f}  best margin over placements {m:+.6f} at c=({p[0]:+.5f},{p[1]:+.5f}) t={math.degrees(p[2]):+.3f}deg", flush=True)
