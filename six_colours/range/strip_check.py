"""strip_check.py family.fam [pieces] : third test of a one-parameter family, written separately; shares no code with exact_check.py or famcheck.py.

Idea: every inequality is made LINEAR in s, so that it holds on a whole s-interval as soon as it holds at the two ends.
 * far-type tile pairs: for each pair of sides e of A and f of B+L a CONSTANT integer vector n with
        n.(x-y) >= F(s)|n|   for the 4 pairs of end points x of e, y of f, at both ends of the s-interval.
   n.(x-y) is affine in x, in y and (x,y,F being affine) in s, therefore it holds for all points of e and f and all s, so |x-y| >= F.
   Equality |x-y| = F is only possible on the face spanned by end point pairs with equality; we demand that at most ONE pair has equality.
 * near-type tile pairs: |p(s)-q(s)| - F(s) is a convex function of s: <=0 at both ends gives <=0 everywhere.
 * planarity: all sides modulo the lattice are pairwise disjoint (or meet only in a common corner), shown by a constant n separating them.
"""

import sys, random
from fractions import Fraction as Fr
from math import hypot, floor, ceil
from collections import Counter, defaultdict


class Bad(Exception):
    pass


def load(fn):
    it = iter(open(fn).read().split())
    P = []
    while True:
        try:
            N = int(next(it))
        except StopIteration:
            return P
        g = lambda k: [int(next(it)) for _ in range(k)]
        d = g(2)
        U = g(2)
        V = g(2)
        n = g(1)[0]
        T = []
        for _ in range(n):
            c, m = g(2)
            T.append((c, [g(4) for _ in range(m)]))
        P.append(dict(N=N, d=d, U=U, V=V, T=T))


SC = 10**17


def ivec(x, y):
    h = hypot(x, y)
    return (int(round(x / h * SC)), int(round(y / h * SC)))


AX = [(1, 0), (-1, 0), (0, 1), (0, -1)]


def mid(p, q):
    return [p[0] + q[0], p[1] + q[1]]  # not used for decisions


def at(p, e):
    return (p[0], p[1]) if e == 0 else (p[2], p[3])


def closest_dir(e, f, w, N):
    """float direction from closest point of f to closest point of e at parameter w (only a hint)"""

    def P(p):
        return (((1 - w) * p[0] + w * p[2]) / N, ((1 - w) * p[1] + w * p[3]) / N)

    a, b, c, d = P(e[0]), P(e[1]), P(f[0]), P(f[1])
    best = None

    def ps(p, a, b):
        vx, vy = b[0] - a[0], b[1] - a[1]
        L = vx * vx + vy * vy
        t = ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / L
        t = min(1.0, max(0.0, t))
        return (a[0] + t * vx, a[1] + t * vy)

    for p in (a, b):
        q = ps(p, c, d)
        v = (p[0] - q[0], p[1] - q[1])
        h = hypot(*v)
        if best is None or h < best[0]:
            best = (h, v)
    for q in (c, d):
        p = ps(q, a, b)
        v = (p[0] - q[0], p[1] - q[1])
        h = hypot(*v)
        if h < best[0]:
            best = (h, v)
    return best


def split(p):
    """moving point on the two halves of the s-interval (times 2)"""
    m = (p[0] + p[2], p[1] + p[3])
    return (2 * p[0], 2 * p[1], m[0], m[1]), (m[0], m[1], 2 * p[2], 2 * p[3])


def strip_ok(e, f, F, n):
    """number of end point pairs with equality at both ends, or None if the certificate n fails"""
    nn = n[0] * n[0] + n[1] * n[1]
    eq = []
    for i in (0, 1):
        for j in (0, 1):
            z = []
            for k in (0, 1):
                x, y = at(e[i], k), at(f[j], k)
                v = n[0] * (x[0] - y[0]) + n[1] * (x[1] - y[1])
                if v <= 0:
                    return None
                w = v * v - F[k] * F[k] * nn
                if w < 0:
                    return None
                z.append(w == 0)
            if z[0] or z[1]:
                eq.append((i, j, z[0] and z[1]))
    return eq


def certify(e, f, F, N, hints, stat, depth=0):
    """dist(e,f) >= F for all s of the interval, equality only at the returned end point pairs"""
    for n in AX + hints:
        r = strip_ok(e, f, F, n)
        if r is not None and len(r) <= 1:
            stat[depth] += 1
            return set(r)
    for w in (0.5, 0.0, 1.0):
        h, v = closest_dir(e, f, w, N)
        if h == 0:
            raise Bad("sides touch")
        n = ivec(*v)
        r = strip_ok(e, f, F, n)
        if r is not None and len(r) <= 1:
            stat[depth] += 1
            return set(r)
    if depth > 40:
        raise Bad("no certificate for a pair of sides")
    E = [split(p) for p in e]
    G = [split(p) for p in f]
    H = ((2 * F[0], F[0] + F[1]), (F[0] + F[1], 2 * F[1]))
    out = set()
    for k in (0, 1):
        out |= certify([p[k] for p in E], [p[k] for p in G], H[k], 2 * N, hints, stat, depth + 1)
    return out


def strictly(p, q, F, N, depth=0):
    """|p-q| > F for all s of the interval, by a constant direction"""
    for w in (0.5, 0.0, 1.0):
        x = (1 - w) * (p[0] - q[0]) / N + w * (p[2] - q[2]) / N
        y = (1 - w) * (p[1] - q[1]) / N + w * (p[3] - q[3]) / N
        n = ivec(x, y)
        nn = n[0] * n[0] + n[1] * n[1]
        v = [n[0] * (at(p, k)[0] - at(q, k)[0]) + n[1] * (at(p, k)[1] - at(q, k)[1]) for k in (0, 1)]
        if all(v[k] > 0 and v[k] ** 2 > F[k] ** 2 * nn for k in (0, 1)):
            return True
    if depth > 40:
        return False
    a, b = split(p), split(q)
    H = ((2 * F[0], F[0] + F[1]), (F[0] + F[1], 2 * F[1]))
    return all(strictly(a[k], b[k], H[k], 2 * N, depth + 1) for k in (0, 1))


def disjoint(e, f, N, depth=0):
    """constant n with n.(x-y) > 0 at both ends for all end points: the sides are disjoint for all s"""

    def good(n):
        return all(
            n[0] * (at(x, k)[0] - at(y, k)[0]) + n[1] * (at(x, k)[1] - at(y, k)[1]) > 0
            for x in e
            for y in f
            for k in (0, 1)
        )

    if any(good(n) for n in AX):
        return True
    for w in (0.5, 0.0, 1.0):
        h, v = closest_dir(e, f, w, N)
        if h < 1e-15:
            raise Bad("two sides (nearly) touch or cross")
        if good(ivec(*v)):
            return True
    if depth > 40:
        raise Bad("sides not separated")
    E = [split(p) for p in e]
    G = [split(p) for p in f]
    return all(disjoint([p[k] for p in E], [p[k] for p in G], 2 * N, depth + 1) for k in (0, 1))


def spread(p, q, r, N, depth=0):
    """p = common corner; directions q-p and r-p never coincide: constant n with n.(q-p) > 0 > n.(r-p) (or >0 on one, <=0 on the other)"""
    A = [(at(q, k)[0] - at(p, k)[0], at(q, k)[1] - at(p, k)[1]) for k in (0, 1)]
    B = [(at(r, k)[0] - at(p, k)[0], at(r, k)[1] - at(p, k)[1]) for k in (0, 1)]
    for m in (0, 1):
        a = (A[m][0] / N, A[m][1] / N)
        b = (B[m][0] / N, B[m][1] / N)
        ha, hb = hypot(*a), hypot(*b)
        if ha == 0 or hb == 0:
            raise Bad("side of length 0")
        n = (
            ivec(a[0] / ha - b[0] / hb, a[1] / ha - b[1] / hb)
            if hypot(a[0] / ha - b[0] / hb, a[1] / ha - b[1] / hb) > 1e-14
            else (1, 0)
        )
        if all(n[0] * x + n[1] * y > 0 for x, y in A) and all(n[0] * x + n[1] * y < 0 for x, y in B):
            return True
    if depth > 40:
        raise Bad("two sides at a corner overlap")
    s = [split(t) for t in (p, q, r)]
    return all(spread(s[0][k], s[1][k], s[2][k], 2 * N, depth + 1) for k in (0, 1))


def run_piece(Q, log):
    N, d, U, V, T = Q["N"], Q["d"], Q["U"], Q["V"], Q["T"]
    assert U[1] == 0 and U[0] > 0 and V[1] > 0 and d[0] > 0 and d[1] > 0 and N > 0
    tr = lambda p, a, b: (p[0] + a * U[0] + b * V[0], p[1] + b * V[1], p[2] + a * U[0] + b * V[0], p[3] + b * V[1])
    # ---- corners modulo the lattice, by comparing integer combinations
    ids = {}
    corner = []  # corner[t][k] = (id,(a,b)) with point = rep + aU+bV
    for c, co in T:
        row = []
        for p in co:
            b = p[1] // V[1]
            a = (p[0] - b * V[0]) // U[0]
            r = tr(p, -a, -b)
            if r not in ids:
                ids[r] = len(ids)
            row.append((ids[r], a, b))
        corner.append(row)
    pts = {v: k for k, v in ids.items()}
    # ---- sides modulo the lattice: unordered, must be used once in each direction
    use = Counter()
    for row in corner:
        m = len(row)
        for k in range(m):
            (i, a, b), (j, a2, b2) = row[k], row[(k + 1) % m]
            use[(i, j, a2 - a, b2 - b)] += 1
    for (i, j, a, b), z in use.items():
        if z != 1 or use.get((j, i, -a, -b), 0) != 1:
            raise Bad("side not used exactly once in each direction")
    sides = [s for s in use if s <= (s[1], s[0], -s[2], -s[3])]
    if len(sides) * 2 != len(use):
        raise Bad("side equal to its own reverse")
    if len(ids) - len(sides) + len(T) != 0:
        raise Bad("Euler number")
    # ---- all sides (with translates) pairwise disjoint, or only sharing a corner, for all s : straight-line drawing on the torus
    S = [((i, 0, 0), (j, a, b)) for (i, j, a, b) in sides]
    P = lambda t: tr(pts[t[0]], t[1], t[2])
    geo = [(P(x), P(y)) for x, y in S]
    bb = [
        (
            min(p[0] for p in g + tuple((q[2], q[3]) for q in g)),
            min(p[1] for p in g + tuple((q[2], q[3]) for q in g)),
            max(p[0] for p in g + tuple((q[2], q[3]) for q in g)),
            max(p[1] for p in g + tuple((q[2], q[3]) for q in g)),
        )
        for g in geo
    ]
    cnt = 0
    for x in range(len(S)):
        for y in range(x, len(S)):
            for a in range(-4, 5):
                for b in range(-4, 5):
                    if x == y and (a, b) <= (0, 0):
                        continue
                    dx, dy = a * U[0] + b * V[0], b * V[1]
                    if (
                        bb[y][0] + dx > bb[x][2]
                        or bb[x][0] > bb[y][2] + dx
                        or bb[y][1] + dy > bb[x][3]
                        or bb[x][1] > bb[y][3] + dy
                    ):
                        continue
                    e = S[x]
                    f = tuple((i, p + a, q + b) for i, p, q in S[y])
                    com = [(i, j) for i in (0, 1) for j in (0, 1) if e[i] == f[j]]
                    cnt += 1
                    if len(com) > 1:
                        raise Bad("double side")
                    if len(com) == 1:
                        i, j = com[0]
                        spread(P(e[i]), P(e[1 - i]), P(f[1 - j]), N)
                    else:
                        disjoint([P(e[0]), P(e[1])], [P(f[0]), P(f[1])], N)
    # translates outside -4..4: sides are short; make sure the box test above would have skipped them
    ext = max(max(abs(t) for t in b) for b in bb)
    if not (5 * V[1] > 2 * ext and 5 * U[0] - 4 * V[0] > 2 * ext):
        raise Bad("translate range too small")
    log["side pairs tested"] = cnt
    # ---- every tile is a face: at s=0 its signed area is positive and the areas add up to the period cell
    tot = 0
    for t, (c, co) in enumerate(T):
        A = sum(co[k][0] * co[(k + 1) % len(co)][1] - co[k][1] * co[(k + 1) % len(co)][0] for k in range(len(co)))
        if A <= 0:
            raise Bad("orientation")
        tot += A
    if tot != 2 * U[0] * V[1]:
        raise Bad("area sum at s=0")
    # ---- distances
    contacts = []
    stat = Counter()
    kinds = Counter()
    R = 4
    big = max(abs(t) for c, co in T for p in co for t in p)
    if not ((R + 1) * V[1] - 2 * big > N and (R + 1) * U[0] - R * V[0] - 2 * big > N):
        raise Bad("translate range too small for distances")
    for i, (ci, A) in enumerate(T):
        for j, (cj, B0) in enumerate(T):
            if j < i or ci != cj:
                continue
            F = d if ci == 6 else (N, N)
            for a in range(-R, R + 1):
                for b in range(-R, R + 1):
                    if i == j and (a, b) < (0, 0):
                        continue
                    B = [tr(p, a, b) for p in B0]
                    ends = [
                        [
                            (at(p, k)[0] - at(q, k)[0]) ** 2 + (at(p, k)[1] - at(q, k)[1]) ** 2 - F[k] ** 2
                            for k in (0, 1)
                        ]
                        for p in A
                        for q in B
                    ]
                    if all(z[0] <= 0 and z[1] <= 0 for z in ends):
                        kinds["near"] += 1
                        for h, z in enumerate(ends):
                            k, l = divmod(h, len(B))
                            if z[0] == 0 or z[1] == 0:
                                if z != [0, 0]:
                                    raise Bad("contact at one end of the piece only")
                                if (i, a, b) != (j, 0, 0) or k < l:
                                    contacts.append((ci, i, k, j, l, a, b))
                        continue
                    if i == j and a == b == 0:
                        raise Bad("tile %d wider than allowed" % i)
                    # directions of exact contacts, used as candidate certificates
                    hints = []
                    for h, z in enumerate(ends):
                        if z[0] == 0 and z[1] == 0:
                            k, l = divmod(h, len(B))
                            hints.append((A[k][0] - B[l][0], A[k][1] - B[l][1]))
                    kinds["far"] += 1
                    con = set()
                    for k in range(len(A)):
                        e = (A[k], A[(k + 1) % len(A)])
                        for l in range(len(B)):
                            f = (B[l], B[(l + 1) % len(B)])
                            for x, y, both in certify(e, f, F, N, hints, stat):
                                # the certificate is tight at this pair of end points; the distance itself is F only if the difference is parallel to n
                                kk, ll = (k + x) % len(A), (l + y) % len(B)
                                z = ends[kk * len(B) + ll]
                                if z == [0, 0]:
                                    con.add((ci, i, kk, j, ll, a, b))
                                else:
                                    # not a contact at the ends: show |p-q| > F strictly for all s with another constant direction
                                    p, r = A[kk], B[ll]
                                    if not strictly(p, r, F, N):
                                        raise Bad("corner pair neither contact nor strictly apart")
                                    log["tight certificates that are no contacts"] = (
                                        log.get("tight certificates that are no contacts", 0) + 1
                                    )
                    contacts += sorted(con)
    log["tile pairs"] = dict(kinds)
    log["certificates by bisection depth"] = dict(stat)
    # ---- corner colours: exhaustive over all choices at the contact corners (no search tricks)
    meet = defaultdict(set)
    for t, row in enumerate(corner):
        for i, a, b in row:
            meet[i].add(T[t][0])
    cons = {
        (c, min(corner[i][k][0], corner[j][l][0]), max(corner[i][k][0], corner[j][l][0]))
        for (c, i, k, j, l, a, b) in contacts
    }
    crit = sorted({v for c in cons for v in c[1:]})
    from itertools import product

    sols = 0
    first = None
    for ch in product(*[sorted(meet[v]) for v in crit]):
        z = dict(zip(crit, ch))
        if all(not (z[p] == c and z[q] == c) for c, p, q in cons):
            sols += 1
            if first is None:
                first = z
    log["contacts"] = len(contacts)
    log["contact points"] = len(crit)
    log["constraints"] = len(cons)
    log["good corner colourings"] = sols
    if not sols:
        raise Bad("no corner colouring")
    return contacts


def main(fn, only=None, quiet=False):
    P = load(fn)
    ok = True
    iv = sorted((Fr(q["d"][0], q["N"]), Fr(q["d"][1], q["N"])) for q in P)
    good = all(x < y for x, y in iv) and all(iv[k + 1][0] <= iv[k][1] for k in range(len(iv) - 1))
    print("interval covered without holes: %s, d from %s to %s" % (good, iv[0][0], iv[-1][1]))
    ok &= good
    for k, q in enumerate(P):
        if only and k not in only:
            continue
        log = {}
        try:
            con = run_piece(q, log)
            print("piece", k, "ok", log)
        except Bad as e:
            ok = False
            print("piece", k, "BAD:", e)
        sys.stdout.flush()
    print("RESULT", "ALL OK" if ok else "NOT OK")
    return ok


if __name__ == "__main__":
    fn = sys.argv[1]
    only = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else None
    sys.exit(0 if main(fn, only) else 1)
