"""clash_closed_form.py file.six [bits] [--both] : rigorous enclosure of the clash rate p of a periodic colouring.

p = D^2/(2 pi |det(U,W)|) * sum of I(P,Q) over the base polygons P and all copies Q of polygons of the same colour,
I(P,Q) = measure{(x,t): x in P, x+(cos t, sin t) in Q}
       = - sum_{e side of P} sum_{f side of Q} (tau_e . tau_f) * int_e int_f G(x-y) ds_x ds_y
with G = max(0, ln|z|) (always valid) or G = max(0, -ln|z|) (valid when P and Q are disjoint): the border formula of
the paper. The double integrals are evaluated in closed form (log, atan, sqrt).
All case distinctions are exact integer tests; all real numbers are Arb balls (python-flint).
With --both the two kernels are compared for every pair of different polygons.
"""

import sys
import time
import numpy as np
from flint import arb, fmpz, ctx
from sixio import load


class OriginInside(Exception):
    pass


def A(n):
    return arb(fmpz(int(n)))


QUARTER = arb(1) / 4
HALF = arb(1) / 2
THREEQ = arb(3) / 4


def side_T(v, w, D, Dsq, mode):
    """sum over the relevant portions (outside the closed unit disk for mode 'out', inside for 'in') of
    int h*gamma(r) ds along the directed side v->w, gamma(r) = ln(r)/2 - 1/4 + 1/(4 r^2),
    h = cross(v,w)/|w-v| (signed distance of the side's line from the origin, right-hand normal).
    v, w are integer points (unit 1/D).  Returns an arb or None (exact zero)."""
    vx, vy = v
    wx, wy = w
    cr = vx * wy - vy * wx
    if cr == 0:
        return None  # line through the origin: h = 0, integrand h*gamma vanishes on the side
    ex, ey = wx - vx, wy - vy
    L2 = ex * ex + ey * ey
    nv = vx * vx + vy * vy
    nw = wx * wx + wy * wy
    inV = nv <= Dsq
    inW = nw <= Dsq
    sv = vx * ex + vy * ey
    sw = wx * ex + wy * ey
    if inV and inW:
        ins = (("V", "W"),)
        outs = ()
    elif inV:
        ins = (("V", "+"),)
        outs = (("+", "W"),)
    elif inW:
        ins = (("-", "W"),)
        outs = (("V", "-"),)
    else:
        if cr * cr < Dsq * L2 and sv < 0 < sw:
            ins = (("-", "+"),)
            outs = (("V", "-"), ("+", "W"))
        else:
            ins = ()
            outs = (("V", "W"),)
    parts = outs if mode == "out" else ins
    if not parts:
        return None
    LD = A(L2).sqrt() * D
    h = A(cr) / LD
    hh = h * h
    coef = hh * HALF + QUARTER
    sstar = None
    tot = arb(0)
    for p1, p2 in parts:
        vals = []
        for pt in (p1, p2):
            if pt == "V":
                s = A(sv) / LD
                sl = s * (A(nv) / Dsq).log()
            elif pt == "W":
                s = A(sw) / LD
                sl = s * (A(nw) / Dsq).log()
            else:
                if sstar is None:
                    sstar = A(Dsq * L2 - cr * cr).sqrt() / LD
                s = sstar if pt == "+" else -sstar
                sl = None  # r = 1 exactly, ln = 0
            vals.append((s, sl))
        (s1, sl1), (s2, sl2) = vals
        t = -THREEQ * h * (s2 - s1) + coef * arb.atan2(h * (s2 - s1), hh + s1 * s2)
        if sl2 is not None:
            t += QUARTER * h * sl2
        if sl1 is not None:
            t -= QUARTER * h * sl1
        tot += t
    return tot


def parallel_contrib(a, b, c, d, D, Dsq, mode):
    """contribution of a pair of parallel sides e = a->b, f = c->d:
    Phi(w11) - Phi(w10) - Phi(w01) + Phi(w00), Phi'' = g, g(w) = G(point at coordinate w on the common line)"""
    ex, ey = b[0] - a[0], b[1] - a[1]
    L2 = ex * ex + ey * ey
    z = {
        (0, 0): (a[0] - c[0], a[1] - c[1]),
        (1, 0): (b[0] - c[0], b[1] - c[1]),
        (0, 1): (a[0] - d[0], a[1] - d[1]),
        (1, 1): (b[0] - d[0], b[1] - d[1]),
    }
    cr = z[(0, 0)][0] * ey - z[(0, 0)][1] * ex
    wi = {k: zz[0] * ex + zz[1] * ey for k, zz in z.items()}
    inside = {k: (zz[0] * zz[0] + zz[1] * zz[1] <= Dsq) for k, zz in z.items()}
    lt1 = cr * cr < Dsq * L2
    if mode == "in":
        if cr == 0 and not (min(wi.values()) > 0 or max(wi.values()) < 0):
            raise OriginInside()
        if not lt1:
            return None
        if not any(inside.values()):
            # all four corners outside the disk; the chord could still lie between them
            ws = sorted(wi.values())
            if ws[0] > 0 or ws[-1] < 0:
                return None
    else:
        if all(inside.values()):
            return None
    LD = A(L2).sqrt() * D
    h = A(abs(cr)) / LD
    hh = h * h

    def Phi0(w):
        r2 = hh + w * w
        v = QUARTER * (w * w - hh) * r2.log() - THREEQ * w * w
        if cr != 0:
            v += h * w * (w / h).atan()
        return v

    if lt1:
        ws = A(Dsq * L2 - cr * cr).sqrt() / LD
        P0s = -THREEQ * ws * ws
        dP0s = -ws
        if cr != 0:
            at = (ws / h).atan()
            P0s += h * ws * at
            dP0s += h * at

    def Phi(k):
        w = A(wi[k]) / LD
        if mode == "out":
            if not lt1:
                return Phi0(w)
            if inside[k]:
                return arb(0)
            aw = abs(w)
            return Phi0(aw) - P0s - (aw - ws) * dP0s
        else:
            if inside[k]:
                return -Phi0(w)
            aw = abs(w)
            return -P0s - (aw - ws) * dP0s

    return Phi((1, 1)) - Phi((1, 0)) - Phi((0, 1)) + Phi((0, 0))


def candidates(P, Q, D, mode):
    """float prefilter; returns index pairs (m, n) that may contribute.  Non-candidates contribute exactly 0:
    mode 'in' : |centre| - (len_e + len_f)/2 >= D(1+1e-6)  =>  every point of e - f has norm > D
    mode 'out': all four corners have norm^2 <= D^2 (1 - 1e-9)  =>  parallelogram inside the unit disk.
    (float64 errors here are below 1e-13 relative, far below the margins.)"""
    Pa = np.array(P, dtype=np.float64)
    Qa = np.array(Q, dtype=np.float64)
    Pb = np.roll(Pa, -1, axis=0)
    Qb = np.roll(Qa, -1, axis=0)
    Df = float(D)
    if mode == "in":
        pm = (Pa + Pb) / 2
        qm = (Qa + Qb) / 2
        pl = np.hypot(*(Pb - Pa).T)
        ql = np.hypot(*(Qb - Qa).T)
        dx = pm[:, None, 0] - qm[None, :, 0]
        dy = pm[:, None, 1] - qm[None, :, 1]
        dist = np.hypot(dx, dy) - (pl[:, None] + ql[None, :]) / 2
        mask = dist < Df * (1 + 1e-6)
    else:
        mask = np.zeros((len(P), len(Q)), dtype=bool)
        for X in (Pa, Pb):
            for Y in (Qa, Qb):
                dx = X[:, None, 0] - Y[None, :, 0]
                dy = X[:, None, 1] - Y[None, :, 1]
                mask |= (dx * dx + dy * dy) > Df * Df * (1 - 1e-9)
    return np.argwhere(mask)


def pair_integral(P, Q, D, mode):
    """rigorous enclosure (arb) of I(P,Q) with kernel 'out' or 'in'.  P, Q: lists of integer points."""
    Dsq = D * D
    nP, nQ = len(P), len(Q)
    cand = candidates(P, Q, D, mode)
    tot = arb(0)
    npar = 0
    nnz = 0
    for m, n in cand:
        m = int(m)
        n = int(n)
        a = P[m]
        b = P[(m + 1) % nP]
        c = Q[n]
        d = Q[(n + 1) % nQ]
        ex, ey = b[0] - a[0], b[1] - a[1]
        fx, fy = d[0] - c[0], d[1] - c[1]
        cx = ex * fy - ey * fx
        if cx == 0:
            npar += 1
            t = parallel_contrib(a, b, c, d, D, Dsq, mode)
            if t is not None:
                tot += t
                nnz += 1
            continue
        verts = (
            (a[0] - c[0], a[1] - c[1]),
            (b[0] - c[0], b[1] - c[1]),
            (b[0] - d[0], b[1] - d[1]),
            (a[0] - d[0], a[1] - d[1]),
        )
        if mode == "in":
            o = -1 if cx > 0 else 1
            if all(
                o * (verts[i][0] * verts[(i + 1) % 4][1] - verts[i][1] * verts[(i + 1) % 4][0]) >= 0 for i in range(4)
            ):
                raise OriginInside()
        S = None
        for i in range(4):
            t = side_T(verts[i], verts[(i + 1) % 4], D, Dsq, mode)
            if t is not None:
                S = t if S is None else S + t
        if S is None:
            continue
        nnz += 1
        dot = ex * fx + ey * fy
        wgt = A(dot) / A(cx)
        if mode == "out":
            tot += wgt * S
        else:
            tot -= wgt * S
    return tot, len(cand), nnz, npar


def perm_pow(perm, c, b):
    if c < 0:
        return c
    if b >= 0:
        for _ in range(b):
            c = perm[c]
    else:
        inv = [0] * len(perm)
        for i, x in enumerate(perm):
            inv[x] = i
        for _ in range(-b):
            c = inv[c]
    return c


def tile_pairs(D, U, W, perm, polys):
    """all ordered pairs (base polygon k, copy (k2,i,j)) of equal colour whose bounding boxes are at distance <= 1
    (exact).  Every other same-colour pair has all mutual distances > 1 and contributes 0."""
    xs = [p[0] for _, pts in polys for p in pts]
    ys = [p[1] for _, pts in polys for p in pts]
    X = max(xs) - min(xs) + D
    Y = max(ys) - min(ys) + D
    det = U[0] * W[1] - U[1] * W[0]
    Ri = (abs(W[1]) * X + abs(W[0]) * Y) // abs(det)
    Rj = (abs(U[1]) * X + abs(U[0]) * Y) // abs(det)
    bbs = []
    for _, pts in polys:
        px = [p[0] for p in pts]
        py = [p[1] for p in pts]
        bbs.append((min(px), max(px), min(py), max(py)))
    out = []
    for k, (col, pts) in enumerate(polys):
        if col < 0:
            continue
        bp = bbs[k]
        for k2, (col2, pts2) in enumerate(polys):
            bq = bbs[k2]
            for i in range(-Ri, Ri + 1):
                for j in range(-Rj, Rj + 1):
                    if perm_pow(perm, col2, j) != col:
                        continue
                    sx = i * U[0] + j * W[0]
                    sy = i * U[1] + j * W[1]
                    gx = max(0, bq[0] + sx - bp[1], bp[0] - (bq[1] + sx))
                    gy = max(0, bq[2] + sy - bp[3], bp[2] - (bq[3] + sy))
                    if gx * gx + gy * gy > D * D:
                        continue
                    out.append((k, k2, i, j))
    return out, (Ri, Rj)


def clash_rate(path, prec=256, both=False, verbose=True):
    ctx.prec = prec
    D, U, W, perm, polys = load(path)
    det = U[0] * W[1] - U[1] * W[0]
    pairs, R = tile_pairs(D, U, W, perm, polys)
    if verbose:
        print("file", path, " prec", prec, "bits", " shift range", R, " candidate tile pairs", len(pairs))
    total = arb(0)
    t0 = time.time()
    rows = {}
    for k, k2, i, j in pairs:
        P = polys[k][1]
        sx = i * U[0] + j * W[0]
        sy = i * U[1] + j * W[1]
        Q = [(x + sx, y + sy) for (x, y) in polys[k2][1]]
        selfp = k2 == k and i == 0 and j == 0
        res = {}
        if selfp:
            modes = ["out"]
        else:
            modes = ["in", "out"] if both else ["in"]
        for mode in modes:
            try:
                res[mode] = pair_integral(P, Q, D, mode)
            except OriginInside:
                # closed tiles touch: the 'in' kernel is not used; fall back to 'out'
                if "out" not in modes:
                    res["out"] = pair_integral(P, Q, D, "out")
        use = "in" if "in" in res else "out"
        val = res[use][0]
        rows[(k, k2, i, j)] = val
        total += val
        if verbose:
            msg = "pair %2d -> (%2d,%2d,%2d) %s  I = %s  [cand %d, nonzero %d, parallel %d]" % (
                k,
                k2,
                i,
                j,
                use,
                val.str(20),
                res[use][1],
                res[use][2],
                res[use][3],
            )
            if len(res) == 2:
                o = res["out"][0]
                msg += "   | out: %s overlap=%s" % (o.str(20), o.overlaps(res["in"][0]))
            print(msg, flush=True)
    cell = A(abs(det)) / (D * D)
    p = total / (2 * arb.pi() * cell)
    if verbose:
        print("time %.1f s" % (time.time() - t0))
        print("sum of I =", total.str(30))
        print("cell area =", cell.str(30))
        print("p =", p.str(30))
        print("p midpoint", p.mid().str(25), " radius", p.rad().str(5))
    return p, rows, (D, U, W, perm, polys)


if __name__ == "__main__":
    path = sys.argv[1]
    prec = 256
    both = False
    for a in sys.argv[2:]:
        if a == "--both":
            both = True
        else:
            prec = int(a)
    p, rows, data = clash_rate(path, prec, both)
    # symmetry check I(P, Q+s) = I(Q, P-s)
    bad = 0
    for (k, k2, i, j), v in rows.items():
        o = rows.get((k2, k, -i, -j))
        if o is None or not v.overlaps(o):
            bad += 1
    print("symmetry check I(P,Q+s) vs I(Q,P-s): mismatches =", bad, "of", len(rows))
    print("enclosure lower end >=", p.lower().str(25), "  upper end <=", p.upper().str(25))
    inv = 1 / p
    M = int(inv.lower().floor().unique_fmpz()) if inv.lower().floor().unique_fmpz() is not None else None
    print("1/p =", inv.str(25), "  largest M with M*hi < 1 (hi = upper end):", M)
    if M is not None:
        print(
            "   check M*p < 1:",
            bool(p * M < 1),
            "  (M+1)*p < 1 certain?",
            bool(p * (M + 1) < 1),
            " (M+1)*p > 1 certain?",
            bool(p * (M + 1) > 1),
        )
