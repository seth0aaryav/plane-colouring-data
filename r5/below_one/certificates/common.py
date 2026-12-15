# Shared float helpers (exploration only; certification is done separately with interval arithmetic).
import numpy as np

S3 = np.sqrt(3.0)
RSTAR = np.sqrt(4/3 - 1/np.sqrt(3))
RT = np.sqrt(1 - RSTAR + RSTAR**2)

def rpm(R):
    q = np.sqrt(4*R*R - 3); return (1 - q)/2, (1 + q)/2

def chord(rho):
    return 2*np.arcsin(1/(2*rho))

def tri_fixed(g):
    """Unit equilateral triangle with centre g (..., 2) and fixed orientation (vertex at 90 deg). Returns (..., 3, 2)."""
    ang = np.radians([90, 210, 330])
    V = np.stack([np.cos(ang), np.sin(ang)], -1)/S3
    return g[..., None, :] + V

def maxgap(P, rho):
    """P: (N, k, 2) points (all nonzero), rho scalar or (N,). Max angular gap (rad) between consecutive cuts of the
    unit circles about the points with the circle |x| = rho. Points whose circle misses the test circle give no cut."""
    P = np.asarray(P, float); N, k, _ = P.shape
    rho = np.broadcast_to(np.asarray(rho, float), (N,))
    s = np.hypot(P[..., 0], P[..., 1]); a = np.arctan2(P[..., 1], P[..., 0])
    cg = (rho[:, None]**2 + s**2 - 1)/(2*rho[:, None]*s)
    ok = np.abs(cg) < 1
    g = np.arccos(np.clip(cg, -1, 1))
    cuts = np.concatenate([np.where(ok, a - g, np.nan), np.where(ok, a + g, np.nan)], 1)
    cuts = np.mod(cuts, 2*np.pi)
    cuts = np.where(np.isnan(cuts), np.inf, cuts)
    cuts.sort(1)
    n = np.isfinite(cuts).sum(1)
    out = np.full(N, 2*np.pi)
    for m in np.unique(n):
        if m == 0: continue
        I = np.where(n == m)[0]; C = cuts[I, :m]
        gaps = np.diff(np.concatenate([C, C[:, :1] + 2*np.pi], 1), axis=1)
        out[I] = gaps.max(1)
    return out

def margin_best(P, R, nrho=200, rho_lo=None, rho_hi_eps=1e-7, return_rho=False):
    """max over a grid of rho in (max(r-,1/2), r+) of maxgap - chord (radians)."""
    rm, rp = rpm(R)
    lo = max(rm, 0.5) + 1e-6 if rho_lo is None else rho_lo
    rhos = np.linspace(lo, rp - rho_hi_eps, nrho)
    P = np.asarray(P, float); best = np.full(len(P), -np.inf); arg = np.zeros(len(P))
    for r in rhos:
        m = maxgap(P, r) - chord(r)
        upd = m > best; best = np.where(upd, m, best); arg = np.where(upd, r, arg)
    return (best, arg) if return_rho else best

def in_domain_tri(P, R):
    rm, rp = rpm(R); s = np.hypot(P[..., 0], P[..., 1])
    return (s < R).all(-1) & ((s > rm) & (s < rp)).any(-1)
