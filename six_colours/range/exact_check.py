"""exact_check.py family.fam [pieces|all] [lo hi] : second exact test of a one-parameter family of periodic polygon colourings, written separately from famcheck.py.  Only Python ints are used for decisions.
lo and hi are the ends of the range of d that the pieces have to cover, as fractions (default 29434/100000 and 307/1000).

Conventions
  u = 1-s, v = s, so u,v >= 0 and u+v = 1.
  A moving point is (x1,y1,x2,y2): position (u*(x1,y1)+v*(x2,y2))/N.
  A homogeneous form of degree n in (u,v) is a tuple c with f = sum c[k] u^(n-k) v^k.
  On 0<=s<=1 such a form is a polynomial in s of degree <= n; if all c[k] > 0 it is > 0 on all of [0,1].

A "stage" is a sub-interval [j/2^k,(j+1)/2^k] of s; the moving points are simply re-evaluated at its two ends
(times 2^k, so everything stays an integer), the motion between the ends is again linear.
"""

import sys, time
from fractions import Fraction as Fr
from math import sqrt
from collections import defaultdict
from famio import read

MAXDEPTH = 200


# ---------- forms -------------------------------------------------------------------------------------------
def mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return tuple(r)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def pos2(c):
    """exact: is the degree-2 form > 0 for every s in [0,1]?"""
    a, b, d = c
    return a > 0 and d > 0 and (b >= 0 or b * b < 4 * a * d)


def nonneg2(c):
    """exact: is the degree-2 form >= 0 for every s in [0,1]?"""
    a, b, d = c
    return a >= 0 and d >= 0 and (b >= 0 or b * b <= 4 * a * d)


def D(p, q):  # p - q as two linear forms (x,y)
    return (p[0] - q[0], p[2] - q[2]), (p[1] - q[1], p[3] - q[3])


def dot(a, b):
    return add(mul(a[0], b[0]), mul(a[1], b[1]))


def crs(a, b):
    return sub(mul(a[0], b[1]), mul(a[1], b[0]))


def dist2(p, q):
    d = D(p, q)
    return dot(d, d)


def halves(*pts):
    """the same moving points on the two halves of the s-interval, everything scaled by 2"""
    L = tuple((2 * p[0], 2 * p[1], p[0] + p[2], p[1] + p[3]) for p in pts)
    R = tuple((p[0] + p[2], p[1] + p[3], 2 * p[2], 2 * p[3]) for p in pts)
    return L, R


def halvesF(f):  # linear form (f1,f2) on the two halves, scaled by 2
    return (2 * f[0], f[0] + f[1]), (f[0] + f[1], 2 * f[1])


def shift(p, t):
    return (p[0] + t[0], p[1] + t[1], p[2] + t[0], p[3] + t[1])


def bbox(pts):
    xs = [p[0] for p in pts] + [p[2] for p in pts]
    ys = [p[1] for p in pts] + [p[3] for p in pts]
    return min(xs), min(ys), max(xs), max(ys)


# ---------- a) tiling ----------------------------------------------------------------------------------------
class Fail(Exception):
    pass


def canon(pc, p):
    """representative of the moving point modulo the period lattice, and the lattice shift (a,b) with p = rep + aU+bV"""
    ux, uy = pc.U
    vx, vy = pc.V
    det = ux * vy - uy * vx
    # solve p(s=0) = a U + b V, take floors
    a = (p[0] * vy - p[1] * vx) // det if det > 0 else (-(p[0] * vy - p[1] * vx)) // (-det)
    b = (ux * p[1] - uy * p[0]) // det if det > 0 else (-(ux * p[1] - uy * p[0])) // (-det)
    t = (a * ux + b * vx, a * uy + b * vy)
    return shift(p, (-t[0], -t[1])), (a, b)


def segs_disjoint(a, b, c, d, depth=0):
    """closed segments ab and cd disjoint for every s of the stage?"""
    if depth == 0:
        A = bbox((a, b))
        B = bbox((c, d))
        if A[2] < B[0] or B[2] < A[0] or A[3] < B[1] or B[3] < A[1]:
            return True
    ab = D(b, a)
    o1 = crs(ab, D(c, a))
    o2 = crs(ab, D(d, a))
    if (pos2(o1) and pos2(o2)) or (pos2(neg(o1)) and pos2(neg(o2))):
        return True
    cd = D(d, c)
    o3 = crs(cd, D(a, c))
    o4 = crs(cd, D(b, c))
    if (pos2(o3) and pos2(o4)) or (pos2(neg(o3)) and pos2(neg(o4))):
        return True
    if depth >= MAXDEPTH:
        return False
    # definite failure at an end of the stage? (proper crossing or touching)
    for e in (0, 2):
        s1, s2, s3, s4 = [(x[e] > 0) - (x[e] < 0) for x in (o1, o2, o3, o4)]
        if s1 * s2 <= 0 and s3 * s4 <= 0 and not (s1 == s2 == s3 == s4 == 0):
            return False
    L, R = halves(a, b, c, d)
    return segs_disjoint(*L, depth + 1) and segs_disjoint(*R, depth + 1)


def corner_ok(p, q, r, depth=0):
    """edges qp and qr meet only in q for every s of the stage (no folding back)"""
    a = D(p, q)
    b = D(r, q)
    c = crs(a, b)
    if pos2(c) or pos2(neg(c)) or pos2(neg(dot(a, b))):
        return True
    if depth >= MAXDEPTH:
        return False
    L, R = halves(p, q, r)
    return corner_ok(*L, depth + 1) and corner_ok(*R, depth + 1)


def check_tiling(pc, rep):
    ux, uy = pc.U
    vx, vy = pc.V
    det = ux * vy - uy * vx
    if det <= 0:
        raise Fail("period vectors not positively oriented")
    # a1) every tile is a simple, positively oriented polygon for every s
    tot = (0, 0, 0)
    for i, (c, co) in enumerate(pc.tiles):
        m = len(co)
        ar = (0, 0, 0)
        for k in range(m):
            p, q = co[k], co[(k + 1) % m]
            if not pos2(dist2(p, q)):
                raise Fail("tile %d: side %d degenerates" % (i, k))
            if not corner_ok(co[k - 1], p, q):
                raise Fail("tile %d: folds back at corner %d" % (i, k))
            ar = add(ar, crs(((p[0], p[2]), (p[1], p[3])), ((q[0], q[2]), (q[1], q[3]))))
        for k in range(m):
            for l in range(k + 2, m):
                if k == 0 and l == m - 1:
                    continue
                if not segs_disjoint(co[k], co[(k + 1) % m], co[l], co[(l + 1) % m]):
                    raise Fail("tile %d: sides %d and %d meet" % (i, k, l))
        if not pos2(ar):
            raise Fail("tile %d: area not positive" % i)
        tot = add(tot, ar)
    # a2) total area = area of the period parallelogram, identically in s   (2*area, (u+v)^2 = (1,2,1))
    if tot != (2 * det, 4 * det, 2 * det):
        raise Fail("areas do not add up: %s" % (Fr(tot[0], 2 * det) - 1))
    # a3) the directed sides cancel in pairs modulo the lattice, identically in s
    E = defaultdict(int)
    inc = defaultdict(list)
    for i, (c, co) in enumerate(pc.tiles):
        m = len(co)
        for k in range(m):
            p, q = co[k], co[(k + 1) % m]
            r, t = canon(pc, p)
            inc[r].append((i, k))
            sh = (r[0] - p[0], r[1] - p[1])
            E[(r, shift(q, sh))] += 1
            r2, t2 = canon(pc, q)
            sh = (r2[0] - q[0], r2[1] - q[1])
            E[(r2, shift(p, sh))] -= 1
    bad = [e for e, z in E.items() if z]
    if bad:
        raise Fail("%d directed sides are not cancelled" % len(bad))
    rep["corners"] = len(inc)
    rep["sides"] = sum(len(co) for c, co in pc.tiles) // 2
    return inc


# ---------- b) distances -------------------------------------------------------------------------------------
class Slack:
    """keeps the smallest strict slack |dist|-F (in true length units)"""

    def __init__(s):
        s.best = {}

    def put(s, kind, val, where):
        if kind not in s.best or val < s.best[kind][0]:
            s.best[kind] = (val, where)


def min_on_unit(c):
    """exact minimum of a degree-2 form on [0,1]: (value, s)"""
    a, b, d = c  # f = a(1-s)^2 + b s(1-s) + d s^2 = a + (b-2a) s + (a-b+d) s^2
    q, l = a - b + d, b - 2 * a
    best = min((Fr(a), Fr(0)), (Fr(d), Fr(1)))
    if q > 0:
        s = Fr(-l, 2 * q)
        if 0 < s < 1:
            v = a + l * s + q * s * s
            best = min(best, (v, s))
    return best


def lin(f, s):
    return f[0] * (1 - s) + f[1] * s


def ve(p, a, b, F, FF, depth=0):
    """for every s of the stage: the point p has distance > F from every point of the closed side ab other than (possibly) a and b.
    True / False.  Reason: per s one of
       t1 <= 0 : a is the nearest point of ab and distance strictly grows from a on
       t2 <= 0 : same with b
       c  >  0 : the whole line through ab is farther than F"""
    ba = D(b, a)
    pa = D(p, a)
    t1 = dot(pa, ba)
    if nonneg2(neg(t1)):
        return True
    bb = dot(ba, ba)
    t2 = sub(bb, t1)
    if nonneg2(neg(t2)):
        return True
    cr = crs(ba, pa)
    c = sub(mul(cr, cr), mul(FF, bb))
    if min(c) > 0:
        return True
    if depth >= MAXDEPTH:
        return False
    for e2, e4 in ((0, 0), (2, 4)):  # definite failure at an end of the stage
        if t1[e2] > 0 and t2[e2] > 0 and c[e4] <= 0:
            return False
    L, R = halves(p, a, b)
    FL, FR = halvesF(F)
    return ve(*L, FL, mul(FL, FL), depth + 1) and ve(*R, FR, mul(FR, FR), depth + 1)


def check_distances(pc, rep, want_slack=True):
    """returns the list of all contacts: (colour, tile i, corner k, tile j, corner l, (a,b)): corner k of tile i and corner l of
    tile j + aU+bV have exactly the forbidden distance for all s.  Raises Fail if anything else is not strictly fine."""
    ux, uy = pc.U
    vx, vy = pc.V
    N = pc.N
    contacts = []
    sl = Slack()
    npairs = {"max": 0, "min": 0, "far": 0}
    boxes = [bbox(co) for c, co in pc.tiles]
    n = len(pc.tiles)
    for i in range(n):
        ci, A = pc.tiles[i]
        for j in range(i, n):
            cj, B0 = pc.tiles[j]
            if ci != cj:
                continue
            F = (pc.d1, pc.d2) if ci == 6 else (N, N)
            FF = mul(F, F)
            Fmax = max(F)
            bi, bj = boxes[i], boxes[j]
            # all lattice shifts for which the boxes (over all s) come within Fmax of each other
            assert uy == 0 and ux > 0 and vy > 0
            # need: bj.y0 + b vy <= bi.y1 + Fmax and bj.y1 + b vy >= bi.y0 - Fmax
            blo = -((bj[3] - bi[1] + Fmax) // vy)
            bhi = (bi[3] + Fmax - bj[1]) // vy
            for b in range(blo - 1, bhi + 2):
                alo = -((bj[2] + b * vx - bi[0] + Fmax) // ux)
                ahi = (bi[2] + Fmax - bj[0] - b * vx) // ux
                for a in range(alo - 1, ahi + 2):
                    if i == j and (b < 0 or (b == 0 and a < 0)):
                        continue  # pair already treated as (B,A)
                    t = (a * ux + b * vx, a * uy + b * vy)
                    if (
                        bj[0] + t[0] - bi[2] > Fmax
                        or bi[0] - bj[2] - t[0] > Fmax
                        or bj[1] + t[1] - bi[3] > Fmax
                        or bi[1] - bj[3] - t[1] > Fmax
                    ):
                        npairs["far"] += 1
                        continue
                    B = [shift(q, t) for q in B0]
                    same = i == j and a == 0 and b == 0
                    # which type?  decided at s=0, then proved for all s
                    d0 = max((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p in A for q in B)
                    typ = "max" if d0 <= F[0] ** 2 else "min"
                    npairs[typ] += 1
                    if same and typ != "max":
                        raise Fail("tile %d has diameter above the forbidden distance" % i)
                    con = []
                    for k, p in enumerate(A):
                        for l, q in enumerate(B):
                            if same and l <= k:
                                continue
                            g = sub(FF, dist2(p, q)) if typ == "max" else sub(dist2(p, q), FF)
                            if g == (0, 0, 0):
                                con.append((k, l))
                                continue
                            if not pos2(g):
                                raise Fail(
                                    "%s-type tiles %d,%d shift %s corners %d,%d: wrong side or touching, min %s"
                                    % (typ, i, j, (a, b), k, l, float(min_on_unit(g)[0] / N**2))
                                )
                            if want_slack and 2 * min(g[0], g[2], g[1]) < N * N // 10:
                                v, s = min_on_unit(g)
                                f = lin(F, s)
                                e2 = f * f - v if typ == "max" else f * f + v
                                val = float(v / N**2) / (sqrt(e2 / N**2) + float(f / N))
                                sl.put(
                                    (("6" if ci == 6 else "1-5"), typ, "corner-corner"),
                                    val,
                                    (pc.idx, i, k, j, l, (a, b), float(s)),
                                )
                    if typ == "min":
                        # corner against side, both ways round
                        for P, Q, w in ((A, B, 0), (B, A, 1)):
                            m = len(Q)
                            for k, p in enumerate(P):
                                x0, x1 = min(p[0], p[2]) - Fmax, max(p[0], p[2]) + Fmax
                                y0, y1 = min(p[1], p[3]) - Fmax, max(p[1], p[3]) + Fmax
                                for l in range(m):
                                    q, r = Q[l], Q[(l + 1) % m]
                                    if (
                                        max(q[0], q[2], r[0], r[2]) < x0
                                        or min(q[0], q[2], r[0], r[2]) > x1
                                        or max(q[1], q[3], r[1], r[3]) < y0
                                        or min(q[1], q[3], r[1], r[3]) > y1
                                    ):
                                        continue
                                    if not ve(p, q, r, F, FF):
                                        raise Fail(
                                            "tiles %d,%d shift %s: corner %d (side of tile %d) comes to within the forbidden distance of side %d"
                                            % (i, j, (a, b), k, w, l)
                                        )
                        # rectangle case: two contacts joined by parallel equal sides would give a whole strip of contacts
                        cs = set(con)
                        mA, mB = len(A), len(B)
                        for k, l in con:
                            for dk in (1, mA - 1):
                                for dl in (1, mB - 1):
                                    k2, l2 = (k + dk) % mA, (l + dl) % mB
                                    if (k2, l2) in cs:
                                        e = D(A[k], B[l])
                                        g = D(A[k2], B[l2])
                                        w = (sub(e[0], g[0]), sub(e[1], g[1]))
                                        ww = add(mul(w[0], w[0]), mul(w[1], w[1]))
                                        if not pos2(ww):
                                            raise Fail("strip of contacts between parallel sides")
                    contacts += [(ci, i, k, j, l, (a, b), typ) for k, l in con]
    rep["pairs"] = npairs
    rep["slack"] = sl.best
    return contacts


# ---------- c) colours of the corners ------------------------------------------------------------------------
def colour_corners(pc, inc, contacts):
    """choose for every corner orbit one of the colours of the tiles meeting there so that no contact keeps equal colours.
    Exhaustive backtracking over the components; returns dict orbit -> colour or raises Fail."""
    col_of = {v: sorted({pc.tiles[i][0] for i, k in lst}) for v, lst in inc.items()}
    cons = set()
    for c, i, k, j, l, (a, b), typ in contacts:
        p = canon(pc, pc.tiles[i][1][k])[0]
        q = canon(pc, pc.tiles[j][1][l])[0]
        assert c in col_of[p] and c in col_of[q]
        cons.add((c,) + tuple(sorted((p, q))))
    adj = defaultdict(list)
    for c, p, q in cons:
        adj[p].append((c, q))
        if q != p:
            adj[q].append((c, p))
    asg = {}
    sys.setrecursionlimit(10000)

    def ok(v, c):
        for cc, w in adj[v]:
            if cc == c and (w == v or asg.get(w) == c):
                return False
        return True

    # order: breadth first inside components
    order = []
    seen = set()
    for v in sorted(adj):
        if v in seen:
            continue
        st = [v]
        seen.add(v)
        while st:
            x = st.pop()
            order.append(x)
            for c, w in adj[x]:
                if w not in seen:
                    seen.add(w)
                    st.append(w)
    nodes = [0]

    def rec(n):
        nodes[0] += 1
        if nodes[0] > 2000000:
            raise Fail("corner colouring search too long")
        if n == len(order):
            return True
        v = order[n]
        for c in col_of[v]:
            if ok(v, c):
                asg[v] = c
                if rec(n + 1):
                    return True
                del asg[v]
        return False

    if not rec(0):
        raise Fail("no admissible colouring of the contact corners exists")
    for v in col_of:
        if v not in asg:
            asg[v] = col_of[v][0]
    # plain re-check of the result
    for v, c in asg.items():
        assert c in col_of[v]
    for c, i, k, j, l, (a, b), typ in contacts:
        p = canon(pc, pc.tiles[i][1][k])[0]
        q = canon(pc, pc.tiles[j][1][l])[0]
        if asg[p] == c and asg[q] == c:
            raise Fail("contact keeps equal colours")
    return asg, cons, col_of


# ---------- d) interval ---------------------------------------------------------------------------------------
def check_interval(pcs, lo, hi):
    iv = sorted((min(Fr(p.d1, p.N), Fr(p.d2, p.N)), max(Fr(p.d1, p.N), Fr(p.d2, p.N))) for p in pcs)
    if iv[0][0] > lo:
        raise Fail("starts at %s" % iv[0][0])
    end = iv[0][1]
    for a, b in iv[1:]:
        if a > end:
            raise Fail("hole between %s and %s" % (end, a))
        end = max(end, b)
    if end < hi:
        raise Fail("ends at %s" % end)
    return iv


def run(path, verbose=True, only=None, lo=Fr(29434, 100000), hi=Fr(307, 1000)):
    pcs = read(path)
    allok = True
    res = []
    try:
        iv = check_interval(pcs, lo, hi)
        print(
            "d) covered: [%s, %s] by %d pieces, consecutive pieces share their end value: %s"
            % (iv[0][0], iv[-1][1], len(iv), all(iv[k][1] == iv[k + 1][0] for k in range(len(iv) - 1)))
        )
    except Fail as e:
        allok = False
        print("d) FAIL:", e)
    for pc in pcs:
        if only is not None and pc.idx not in only:
            continue
        t0 = time.time()
        rep = {}
        st = "a"
        try:
            inc = check_tiling(pc, rep)
            st = "b"
            con = check_distances(pc, rep)
            st = "c"
            asg, cons, col_of = colour_corners(pc, inc, con)
            byc = defaultdict(int)
            for c in con:
                byc[(c[0], c[6], "own tile" if c[1] == c[3] and c[5] == (0, 0) else "two tiles")] += 1
            print(
                "piece %2d ok  d %.12f..%.12f corners %d sides %d tile pairs %s contacts %d  %s  constraints(mod lattice) %d  %.1fs"
                % (
                    pc.idx,
                    pc.d1 / pc.N,
                    pc.d2 / pc.N,
                    rep["corners"],
                    rep["sides"],
                    rep["pairs"],
                    len(con),
                    dict(byc),
                    len(cons),
                    time.time() - t0,
                )
            )
            if verbose:
                for k, (v, w) in sorted(rep["slack"].items()):
                    print("      slack %-34s %.4e at (piece,tile,corner,tile,corner,shift,s)=%s" % (k, v, w))
            res.append((pc, inc, con, asg, cons, col_of, rep))
        except Fail as e:
            allok = False
            print("piece %2d FAIL in part %s): %s" % (pc.idx, st, e))
        sys.stdout.flush()
    print("RESULT:", "ALL OK" if allok else "NOT OK")
    return allok, res


if __name__ == "__main__":
    path = sys.argv[1]
    only = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 and sys.argv[2] != "all" else None
    lo, hi = (Fr(sys.argv[3]), Fr(sys.argv[4])) if len(sys.argv) > 4 else (Fr(29434, 100000), Fr(307, 1000))
    ok, _ = run(path, only=only, lo=lo, hi=hi)
    sys.exit(0 if ok else 1)
