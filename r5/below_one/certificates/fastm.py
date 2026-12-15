# Fast float margin for a single configuration, vectorized over rho (exploration only).
import numpy as np
from common import rpm, chord

def rho_grid(R, n=240, eps=1e-7):
    rm, rp = rpm(R); lo = max(rm, 0.5) + 1e-6
    return np.linspace(lo, rp - eps, n)

def margins_rho(P, rhos):
    """P: (k,2) nonzero points; returns array over rhos of (max gap - chord) in radians."""
    P = np.asarray(P, float)
    s = np.hypot(P[:, 0], P[:, 1]); a = np.arctan2(P[:, 1], P[:, 0])
    r = rhos[:, None]
    cg = (r**2 + s[None]**2 - 1)/(2*r*s[None])
    ok = np.abs(cg) < 1
    g = np.arccos(np.clip(cg, -1, 1))
    cuts = np.concatenate([np.where(ok, a[None] - g, np.inf), np.where(ok, a[None] + g, np.inf)], 1)
    fin = np.isfinite(cuts)
    cuts = np.where(fin, np.mod(cuts, 2*np.pi), np.inf)
    cuts.sort(1)
    n = fin.sum(1)
    out = np.empty(len(rhos))
    for m in np.unique(n):
        idx = np.where(n == m)[0]
        if m == 0: out[idx] = 2*np.pi; continue
        C = cuts[idx, :m]
        gaps = np.diff(np.concatenate([C, C[:, :1] + 2*np.pi], 1), axis=1)
        out[idx] = gaps.max(1)
    return out - chord(rhos)

def margin1(P, R, n=240, rhos=None):
    if rhos is None: rhos = rho_grid(R, n)
    m = margins_rho(P, rhos); k = int(np.argmax(m))
    return m[k], rhos[k]
