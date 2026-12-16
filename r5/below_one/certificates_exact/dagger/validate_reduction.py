"""
validate_reduction.py -- float brute force in the ORIGINAL pair space (NOT part of the proof).

Independent of the (t, x) reduction: sample pairs p = s1 e(0), q = s2 e(phi) in the closed rim zone,
decide compatibility directly (every crossing w of C_p, C_q with |w| < R has both apexes of (p,w) and of
(q,w) at norm >= R), and evaluate the far-arc margin at rho = r+:
    G = 360 - c(r+) - max(2 gamma1, 2 gamma2, gamma1 + gamma2 + phi).
Checks, for every compatible pair:
  (V1) G >= min(F1(R), F2(R)) - tol           [the certified conclusion near R*; and G > 0 everywhere]
  (V2) phi <= c(R) + tol                       [separation]
  (V3) no crossing in D_R  =>  q's cap on dD_R lies in p's (or vice versa) and G >= F1(R)   [case-N lemma]
  (V4) a crossing w in D_R  =>  |w| <= r_- and both p, q are within mu(|w|) of -w^   [case-C parametrisation]
Sampling: uniform, plus concentrated near the two corners (F2: s ~ R, phi ~ c(R); F1: s ~ r+, phi ~ 0).
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import numpy as np
import math
import sys
sys.path.insert(0, '.')
import dg

rng = np.random.default_rng(20261216)
D = np.pi / 180


def run(R, N):
    r = dg.rp_f(R)
    rm = 1 - r
    c = lambda x: 2 * np.arcsin(1 / (2 * x))
    gam = lambda s: np.arccos(np.clip((r * r + s * s - 1) / (2 * r * s), -1, 1))
    cR = c(R)
    parts = []
    # uniform
    parts.append((r + (R - r) * rng.random(N), r + (R - r) * rng.random(N), np.pi * rng.random(N)))
    # near F2 corner
    e = rng.random(N) ** 3
    parts.append((R - 0.02 * e * rng.random(N), R - 0.02 * e * rng.random(N), cR + 0.05 * (rng.random(N) - 0.5) * e))
    # near the window boundary in general (phi up to c(R)+, all radii)
    parts.append((r + (R - r) * rng.random(N), r + (R - r) * rng.random(N), (cR + 0.02) * rng.random(N)))
    # near F1 corner
    e = rng.random(N) ** 3
    parts.append((r + 0.02 * e * rng.random(N), r + 0.02 * e * rng.random(N), 0.3 * e * rng.random(N)))
    s1 = np.concatenate([p[0] for p in parts])
    s2 = np.concatenate([p[1] for p in parts])
    ph = np.concatenate([p[2] for p in parts])
    s1 = np.clip(s1, r, R)
    s2 = np.clip(s2, r, R)
    ph = np.clip(ph, 0, np.pi)
    P = np.stack([s1, 0 * s1], -1)
    Q = np.stack([s2 * np.cos(ph), s2 * np.sin(ph)], -1)
    d = Q - P
    Dd = np.linalg.norm(d, axis=-1)
    same = Dd < 1e-13
    Dd = np.where(same, 1, Dd)
    m = (P + Q) / 2
    h = np.sqrt(np.clip(1 - Dd * Dd / 4, 0, None))
    nrm = np.stack([-d[:, 1], d[:, 0]], -1) / Dd[:, None]
    W = [m + h[:, None] * nrm, m - h[:, None] * nrm]

    def apex_ok(A, B):
        dd = B - A
        nn = np.stack([-dd[:, 1], dd[:, 0]], -1)
        mm = (A + B) / 2
        t1 = mm + np.sqrt(3) / 2 * nn
        t2 = mm - np.sqrt(3) / 2 * nn
        return (np.linalg.norm(t1, axis=-1) >= R - 1e-13) & (np.linalg.norm(t2, axis=-1) >= R - 1e-13)
    compat = np.ones(len(s1), bool)
    anyin = np.zeros(len(s1), bool)
    for w in W:
        inD = (np.linalg.norm(w, axis=-1) < R) & ~same
        anyin |= inD
        ok = apex_ok(P, w) & apex_ok(Q, w)
        compat &= ~inD | ok
    g1, g2 = gam(s1), gam(s2)
    G = 2 * np.pi - c(r) - np.maximum(np.maximum(2 * g1, 2 * g2), g1 + g2 + ph)
    F1, F2 = dg.F1_f(R), dg.F2_f(R)
    tol = 1e-9
    C = compat
    v1 = np.sum(C & (G < min(F1, F2) - tol))
    v1b = np.sum(C & (G <= 0))
    v2 = np.sum(C & (ph > cR + 1e-9))
    # (V3) case N
    psi = lambda s: np.arccos(np.clip((R * R + s * s - 1) / (2 * R * s), -1, 1))
    ps1, ps2 = psi(s1), psi(s2)
    nested = C & ~anyin & ~same
    capin = (ph + np.minimum(ps1, ps2) <= np.maximum(ps1, ps2) + 1e-9)
    v3 = np.sum(nested & ~capin) + np.sum(nested & (G < F1 - tol))
    # (V4) case C
    v4 = 0
    for w in W:
        inD = (np.linalg.norm(w, axis=-1) < R) & ~same & C
        if not inD.any():
            continue
        t = np.linalg.norm(w[inD], axis=-1)
        v4 += np.sum(t > rm + 1e-9)
        mu = np.array([dg.mu_f(tt, R) for tt in t])
        for X in (P[inD], Q[inD]):
            v = X - w[inD]
            ang = np.abs(np.angle((v[:, 0] + 1j * v[:, 1]) / (-(w[inD][:, 0] + 1j * w[inD][:, 1]))))
            v4 += np.sum(ang > mu + 1e-7)
    j = np.argmin(np.where(C, G, 9))
    print('R = R* + %.1e: %8d pairs, %7d compatible (%6d nested, %6d with a crossing in D_R); min G = %.5f deg at '
          '(s1,s2,phi) = (%.5f, %.5f, %.4f deg); F1 = %.5f, F2 = %.5f deg; max compatible phi = %.4f deg vs c(R) = %.4f; '
          'violations V1 %d (G<=0: %d), V2 %d, V3 %d, V4 %d'
          % (R - dg.fRSTAR, len(s1), C.sum(), nested.sum(), (C & anyin).sum(), G[j] / D, s1[j], s2[j], ph[j] / D,
             F1 / D, F2 / D, np.max(np.where(C, ph, 0)) / D, cR / D, v1, v1b, v2, v3, v4), flush=True)
    return v1 + v1b + v2 + v3 + v4


if __name__ == '__main__':
    bad = 0
    for dR in [1e-6, 1e-5, 1e-4, 1e-3, 5e-3, 0.01, 0.02, 0.04, dg.fRT - dg.fRSTAR]:
        bad += run(dg.fRSTAR + dR, 400000)
    print('total violations: %d  (float validation of the reduction; not part of the proof)' % bad)
