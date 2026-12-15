# N3 certification, case (c), three rim points (superset: no crossing constraint, any angles).
# p_i = s_i (cos f_i, sin f_i), f_1 = 0 (rotation), 0 <= f_2 <= f_3 <= 2pi (labelling), s_i in [r+, R] (closed superset).
# For every configuration we exhibit rho in (max(r-,1/2), r+) and an arc of |x|=rho longer than c(rho) meeting none
# of the three unit circles.  Cut angles f_i +- gamma(s_i, rho); gamma is bounded via monotonicity in s (ivlib).
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sys, math, time
import numpy as np
from mpmath import iv, mpf
from ivlib import *
from fastm import margins_rho

def certify(Rstr, step_deg=4.0, nrho=48, max_boxes=3_000_000, verbose=True, witnesses=None, smin_override=None, rho_hi_override=None):
    Rf = float(mpf(Rstr)); rm, rp = rpm_iv(Rstr)
    smin = float(rp.a) - 1e-12; smax = Rf + 1e-12          # superset of [r+, R]
    rho_lo = max(0.5, float(rm.b)) + 1e-6; rho_hi = float(rp.a) - 2e-7
    if smin_override is not None: smin = smin_override
    if rho_hi_override is not None: rho_hi = min(rho_hi, rho_hi_override)
    print("   rim-triple domain: s in [%.10f, %.10f], rho grid in [%.6f, %.10f]" % (smin, smax, rho_lo, rho_hi))
    rhos = np.linspace(rho_lo, rho_hi, nrho)
    assert rhos[0] > 0.5 and rhos[0] > rm.b and rhos[-1] < rp.a
    ch = [chord_hi(r) for r in rhos]
    def sint(lev, j):
        w = (smax - smin)/2**lev
        return smin + j*w, smin + (j+1)*w
    def gam(lev, j, k):
        a, b = sint(lev, j)
        return gamma_bounds(a, b, float(rhos[k]))
    n = int(round(360/step_deg)); st = math.radians(step_deg)
    stack = []
    for i in range(n):
        for j in range(i, n):
            stack.append((i*st, (i+1)*st, j*st, (j+1)*st, (0, 0), (0, 0), (0, 0)))
    t0 = time.time(); ncert = 0; nsplit = 0; fails = []; worst = (9, None); nb = 0
    while stack:
        b = stack.pop(); nb += 1
        if nb > max_boxes: print("box budget exhausted"); break
        f2a, f2b, f3a, f3b, S1, S2, S3 = b
        # float guidance at the box centre
        sc = [0.5*sum(sint(*S)) for S in (S1, S2, S3)]
        fc = [0.0, 0.5*(f2a+f2b), 0.5*(f3a+f3b)]
        P = np.array([[sc[i]*math.cos(fc[i]), sc[i]*math.sin(fc[i])] for i in range(3)])
        mf = margins_rho(P, rhos)
        order = np.argsort(-mf)[:3]
        ok = False; bestk = None; bestm = -9
        for k in order:
            ints = []
            for (al, ah, S) in ((0.0, 0.0, S1), (f2a, f2b, S2), (f3a, f3b, S3)):
                ints += cut_intervals(al, ah, gam(S[0], S[1], k))
            L, wa, wb = free_arc_witness(ints)
            m = L - ch[k]
            if m > bestm: bestm, bestk = m, k
            if m > 0:
                ok = True
                if witnesses is not None: witnesses.append((b, sint(*S1), sint(*S2), sint(*S3), float(rhos[k]), wa, wb))
                break
        if ok:
            ncert += 1
            if bestm < worst[0]: worst = (bestm, b, rhos[bestk])
            continue
        # split: largest uncertainty contribution at the best rho tried
        k = bestk
        contrib = [f2b - f2a, f3b - f3a]
        for S in (S1, S2, S3):
            g = gam(S[0], S[1], k)
            contrib.append(0 if g is None else g[1] - g[0])
        dmax = int(np.argmax(contrib))
        if max(contrib) < 1e-7:
            fails.append(b); continue
        nsplit += 1
        if dmax == 0:
            m = 0.5*(f2a+f2b); stack += [(f2a, m, f3a, f3b, S1, S2, S3), (m, f2b, f3a, f3b, S1, S2, S3)]
        elif dmax == 1:
            m = 0.5*(f3a+f3b); stack += [(f2a, f2b, f3a, m, S1, S2, S3), (f2a, f2b, m, f3b, S1, S2, S3)]
        else:
            Ss = [S1, S2, S3]; lev, j = Ss[dmax-2]
            A = list(Ss); B = list(Ss)
            A[dmax-2] = (lev+1, 2*j); B[dmax-2] = (lev+1, 2*j+1)
            stack += [(f2a, f2b, f3a, f3b, *A), (f2a, f2b, f3a, f3b, *B)]
        if verbose and nb % 50000 == 0:
            print("   ... %d boxes, %d certified, %d splits, stack %d, %.0fs" % (nb, ncert, nsplit, len(stack), time.time()-t0)); sys.stdout.flush()
    print("R=%s: rim triples: %d boxes processed, %d certified, %d splits, FAILED %d, %.0fs" % (Rstr, nb, ncert, nsplit, len(fails), time.time()-t0))
    if worst[1] is not None:
        print("   smallest certified margin %.4f deg (box %s, rho=%.6f)" % (math.degrees(worst[0]), [round(math.degrees(x), 3) if isinstance(x, float) else x for x in worst[1]], worst[2]))
    if fails: print("   failed:", fails[:5])
    return fails

if __name__ == "__main__":
    for Rstr in sys.argv[1:]:
        certify(Rstr); sys.stdout.flush()
