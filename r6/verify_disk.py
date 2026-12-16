"""Exact verification of a colouring of the open disk D_R (centre 0) whose colour classes are unions of faces of the
arrangement of unit circles about given centres. Arithmetic: mpmath with DPS digits.

Input JSON: R, centres (floats, and optionally exact expressions in centres_exact and R_exact), faces = [{rep: an interior point, colour}].
The arrangement is rebuilt exactly. Vertices are pairwise circle intersections, the rim |x| = R included. Edges are
arcs between consecutive vertices. A face is identified by its sign vector, which says inside or outside each unit
circle; the check fails if two coloured faces share a sign vector. A face missing from the dump (a tiny face) is
coloured greedily if some colour is compatible; otherwise the check fails.

For faces f, g with closures F, G, dmin and dmax are attained at critical pairs of boundary arcs:
- endpoint pairs;
- endpoint to nearest or farthest point of the other circle;
- the four points on the line of centres;
- circle intersections, which give distance 0.

Since faces are open and connected, the colouring is proper iff
- diam(F) <= 1 for every face, and
- for every two faces of one colour, dmin(F, G) >= 1 or dmax(F, G) <= 1.

Values within TIE of 1 are reported as tight; they must be explained exactly, for example a vertex that is a centre.
Usage: python -I verify_disk.py colouring.json [DPS]"""
import json, sys, itertools
from mpmath import mp, mpf, mpc, sqrt, atan2, cos, sin, pi, fabs

DPS = int(sys.argv[2]) if len(sys.argv) > 2 else 30
mp.dps = DPS
TIE = mpf(10) ** (-(DPS - 8))
TWOPI = 2 * pi


def ang_in(t, a0, a1):
    return ((t - a0) % TWOPI) <= (a1 - a0) + TIE


def pt(c, r, t):
    return c + r * mpc(cos(t), sin(t))


def circ_inter(c1, r1, c2, r2):
    d = abs(c2 - c1)
    if d < TIE or d > r1 + r2 + TIE or d < fabs(r1 - r2) - TIE:
        return []
    a = (r1 ** 2 - r2 ** 2 + d ** 2) / (2 * d)
    h2 = r1 ** 2 - a ** 2
    h = sqrt(h2) if h2 > 0 else mpf(0)
    u = (c2 - c1) / d
    m = c1 + a * u
    if h < TIE:
        return [m]
    return [m + h * mpc(-u.imag, u.real), m - h * mpc(-u.imag, u.real)]


def arc_minmax(A, B):
    (cA, rA, a0, a1), (cB, rB, b0, b1) = A, B
    PA = [pt(cA, rA, a0), pt(cA, rA, a1)]
    PB = [pt(cB, rB, b0), pt(cB, rB, b1)]
    cands = [abs(p - q) for p in PA for q in PB]
    for (P, cC, rC, c0, c1) in ((PA, cB, rB, b0, b1), (PB, cA, rA, a0, a1)):
        for p in P:
            dvec = p - cC
            if abs(dvec) > TIE:
                t = atan2(dvec.imag, dvec.real)
                for tt in (t, t + pi):
                    if ang_in(tt, c0, c1):
                        cands.append(abs(p - pt(cC, rC, tt)))
    D = cB - cA
    if abs(D) > TIE:
        u = atan2(D.imag, D.real)
        for th in (u, u + pi):
            for ph in (u, u + pi):
                if ang_in(th, a0, a1) and ang_in(ph, b0, b1):
                    cands.append(abs(pt(cA, rA, th) - pt(cB, rB, ph)))
    else:  # concentric: distance depends on the angle difference only
        lo, hi = a0 - b1, a1 - b0
        for target, val in ((mpf(0), fabs(rA - rB)), (pi, rA + rB)):
            k = mp.ceil((lo - target) / TWOPI)
            if target + k * TWOPI <= hi + TIE:
                cands.append(val)
    for x in circ_inter(cA, rA, cB, rB):
        ta = atan2((x - cA).imag, (x - cA).real); tb = atan2((x - cB).imag, (x - cB).real)
        if ang_in(ta, a0, a1) and ang_in(tb, b0, b1):
            cands.append(mpf(0))
    return min(cands), max(cands)


def main():
    data = json.load(open(sys.argv[1]))
    NS = {k: getattr(mp, k) for k in ('sqrt', 'pi', 'cos', 'sin', 'mpf')}
    ev = lambda v: mp.mpf(eval(v, {'__builtins__': {}}, NS)) if isinstance(v, str) else mpf(v)
    R = ev(data.get('R_exact', data['R']))
    C = [mpc(ev(x), ev(y)) for x, y in data.get('centres_exact', data['centres'])]; n = len(C)
    circles = [(c, mpf(1)) for c in C] + [(mpc(0), R)]
    def sign(x):
        return tuple(bool(abs(x - c) < 1) for c in C)
    # vertices on each circle
    onc = {i: [] for i in range(len(circles))}
    for i, j in itertools.combinations(range(len(circles)), 2):
        for x in circ_inter(*circles[i], *circles[j]):
            if abs(x) <= R + TIE:
                for k in (i, j):
                    c, r = circles[k]; onc[k].append(atan2((x - c).imag, (x - c).real) % TWOPI)
    arcs = []   # (circle index, arc tuple)
    for k, (c, r) in enumerate(circles):
        ts = sorted(set([mp.nstr(t, DPS - 5) for t in onc[k]]), key=lambda s: mpf(s))
        ts = [mpf(s) for s in ts]
        segs = [(ts[i], ts[i + 1]) for i in range(len(ts) - 1)] + ([(ts[-1], ts[0] + TWOPI)] if ts else [(mpf(0), TWOPI)])
        for a0, a1 in segs:
            mid = pt(c, r, (a0 + a1) / 2)
            if k < n and not (abs(mid) < R):
                continue
            arcs.append((k, (c, r, a0, a1)))
    # sides of each arc -> sign vectors
    eps = mpf(10) ** (-(DPS // 2))
    face_arcs = {}
    for k, A in arcs:
        c, r, a0, a1 = A
        tm = (a0 + a1) / 2; m = pt(c, r, tm); nrm = mpc(cos(tm), sin(tm))
        for s in ((1, -1) if k < n else (-1,)):
            x = m + s * eps * nrm
            if abs(x) < R:
                face_arcs.setdefault(sign(x), []).append(A)
    # colours from the dump
    col = {}
    for f in data['faces']:
        if f['rep'] is None: continue
        x = mpc(*f['rep'])
        if min(fabs(abs(x - c) - 1) for c in C) < mpf('1e-9'):
            print('REP ON A CIRCLE', f); return 2
        key = sign(x)
        if key in col and col[key] != f['colour']:
            print('AMBIGUOUS: two dumped faces share a sign vector with different colours'); return 2
        col[key] = f['colour']
    keys = list(face_arcs)
    missing = [K for K in keys if K not in col]
    print(f'R={data["R"]} centres={n} exact faces={len(keys)} coloured in dump={sum(K in col for K in keys)} missing={len(missing)}')
    # pairwise extremes
    ext = {}
    def fext(K1, K2):
        key = (K1, K2) if K1 <= K2 else (K2, K1)
        if key not in ext:
            lo, hi = mpf('inf'), mpf(0)
            for A in face_arcs[K1]:
                for B in face_arcs[K2]:
                    a, b = arc_minmax(A, B); lo = min(lo, a); hi = max(hi, b)
            ext[key] = (lo, hi)
        return ext[key]
    def ok_pair(K1, K2):
        lo, hi = fext(K1, K2)
        if K1 == K2: return hi <= 1 + TIE, (hi, 'diam')
        return (lo >= 1 - TIE) or (hi <= 1 + TIE), (lo, hi)
    for K in missing:   # greedy colouring of faces absent from the dump
        for c in range(data['k']):
            if ok_pair(K, K)[0] and all(ok_pair(K, L)[0] for L in keys if col.get(L) == c):
                col[K] = c; break
        else:
            print('MISSING FACE CANNOT BE COLOURED', K); return 1
    bad = 0; tight = []
    for K in keys:
        good, (d, _) = ok_pair(K, K)
        if not good: bad += 1; print('FACE DIAMETER > 1:', mp.nstr(d, 12))
        if fabs(d - 1) < TIE: tight.append(('diam', K))
    for K1, K2 in itertools.combinations(keys, 2):
        if col[K1] != col[K2]: continue
        good, (lo, hi) = ok_pair(K1, K2)
        if not good:
            bad += 1; print(f'VIOLATION colour {col[K1]}: dmin {mp.nstr(lo, 15)} dmax {mp.nstr(hi, 15)}')
        if fabs(lo - 1) < TIE or fabs(hi - 1) < TIE: tight.append(('pair', K1, K2))
    print(f'violations={bad} tight={len(tight)} colours used={len(set(col.values()))}')
    for t in tight[:12]: print('   tight:', t[0], 'colour', col[t[1]])
    print('RESULT:', 'VERIFIED' if bad == 0 else 'FAILED')
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
