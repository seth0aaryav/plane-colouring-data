"""fam.py : one-parameter family of six-colourings (five colours avoid 1, the sixth avoids d) whose sixth-colour spots are exactly as wide as the gaps between them.
Eight corner points per cell and the periods form an exact symmetric frame:
   A,A' = (+-d/2, y)   B,B' = (-+d/2, -y)   E,F = (X -+ d/2, 0)   C,C' = -(E,F)     X^2+y^2 = 1
   U = (2w, 0)   V = (w, v)     (w-X)^2 + (v-y)^2 = 1
All other corners and border points are free; their common safety margin m is maximised by sequential linear programming.
usage: fam.py start.gmap out.npz d1 [d2] [spacing] [iterations]"""

import sys, time, numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize import linprog


class Pat:
    """nodes (mod periods), faces = colour + list of (node, a, b)"""

    def __init__(s, f=None):
        if f is None:
            return
        L = [l.split() for l in open(f) if not l.startswith("#")]
        assert L[0][1] == "0"
        s.G = np.array(list(map(float, L[0][2:6]))).reshape(2, 2)
        nv, ne = map(int, L[0][6:8])
        P = [[float(a) for a in l] for l in L[1 : 1 + nv]]
        s.nc = nv
        s.edges = []
        H = {}
        for e, l in enumerate(L[1 + nv : 1 + nv + ne]):
            u, v, a, b, c1, c2, n1, n2, m = map(int, l[:9])
            q = np.array(list(map(float, l[9 : 9 + 2 * m]))).reshape(-1, 2)
            ids = list(range(len(P), len(P) + m))
            P += q.tolist()
            s.edges.append((u, v, a, b, ids))
            H[2 * e] = (a, b, c1, n1, [(u, 0, 0)] + [(i, 0, 0) for i in ids])
            H[2 * e + 1] = (-a, -b, c2, n2, [(v, 0, 0)] + [(i, -a, -b) for i in ids[::-1]])
        s.P = np.array(P)
        s.F = []
        seen = set()
        for h0 in H:
            if h0 in seen:
                continue
            h = h0
            a = b = 0
            p = []
            while 1:
                seen.add(h)
                da, db, c, n, q = H[h]
                p += [(i, x + a, y + b) for i, x, y in q]
                a += da
                b += db
                h = n
                if h == h0:
                    break
            s.F.append((H[h0][2], p))

    def poly(s, k, P=None, G=None):
        P = s.P if P is None else P
        G = s.G if G is None else G
        q = s.F[k][1]
        i = [x[0] for x in q]
        ab = np.array([x[1:] for x in q], float)
        return P[i] + ab @ G

    def resample(s, h, keep=()):
        """borders with about equal spacing h; corners stay"""
        P = s.P[: s.nc].tolist()
        E = []
        mp = {}
        for e, (u, v, a, b, ids) in enumerate(s.edges):
            q = (
                np.vstack([s.P[u], s.P[ids], s.P[v] + np.array([a, b]) @ s.G])
                if ids
                else np.vstack([s.P[u], s.P[v] + np.array([a, b]) @ s.G])
            )
            L = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
            m = max(1, int(round(L[-1] / h))) - 1
            t = L[-1] * np.arange(1, m + 1) / (m + 1)
            new = np.c_[np.interp(t, L, q[:, 0]), np.interp(t, L, q[:, 1])]
            k = list(range(len(P), len(P) + m))
            P += new.tolist()
            mp[e] = (ids, k)
            E.append((u, v, a, b, k))
        old = {}
        for e, (ids, k) in mp.items():
            for i in ids:
                old[i] = e
        F = []
        for c, p in s.F:
            q = []
            done = None
            for j, (i, a, b) in enumerate(p):
                if i < s.nc:
                    q.append((i, a, b))
                    done = None
                else:
                    e = old[i]
                    if done == e:
                        continue
                    done = e
                    ids, k = mp[e]
                    q += [
                        (x, a, b)
                        for x in (
                            k
                            if i == ids[0]
                            and (len(ids) > 1 and p[(j + 1) % len(p)][0] == ids[1] or len(ids) == 1 and s.fwd(p, j, e))
                            else k[::-1]
                        )
                    ]
            F.append((c, q))
        # borders without inner points before but with some now
        s2 = Pat()
        s2.G = s.G.copy()
        s2.nc = s.nc
        s2.P = np.array(P)
        s2.edges = E
        s2.F = F
        return s2

    def fwd(s, p, j, e):
        return p[j - 1][0] == s.edges[e][0] and (s.edges[e][0] != s.edges[e][1] or True)


def special(S, d):
    """find the eight corners of the frame in a computed pattern: ends of the two widest spots and facing ends of neighbouring spots"""
    X = []
    Y = []
    for i, (c, p) in enumerate(S.F):
        if c >= 0:
            continue
        q = S.poly(i)
        D = np.hypot(*(q[:, None] - q[None]).transpose(2, 0, 1))
        for u, v in np.argwhere(D > d - 3e-5):
            if u < v and p[u][0] < S.nc and p[v][0] < S.nc:
                X.append((p[u], p[v]))
        for j, (c2, r) in enumerate(S.F):
            if c2 >= 0:
                continue
            for a in range(-2, 3):
                for b in range(-2, 3):
                    if (i, 0, 0) >= (j, a, b) and i >= j and not (i == j and (a, b) > (0, 0)):
                        continue
                    z = S.poly(j) + np.array([a, b]) @ S.G
                    D = np.hypot(*(q[:, None] - z[None]).transpose(2, 0, 1))
                    for u, v in np.argwhere(D < d + 3e-5):
                        if p[u][0] < S.nc and r[v][0] < S.nc:
                            Y.append((p[u], (r[v][0], r[v][1] + a, r[v][2] + b)))
    return X, Y


class Frame:
    """maps variables z = (X, w, free coordinates) to all node positions for a given d"""

    def __init__(s, S, d):
        pos = lambda t: S.P[t[0]] + np.array(t[1:], float) @ S.G
        X, Y = special(S, d)
        par = lambda p, q: abs(p[0] * q[1] - p[1] * q[0]) < 0.03 * np.hypot(*p) * np.hypot(*q)
        vec = lambda q: pos(q[1]) - pos(q[0])
        best = None
        for q in X:  # the axis: two wide spots and two facing pairs in the same direction
            x2 = [r for r in X if par(vec(q), vec(r))]
            y2 = [r for r in Y if par(vec(q), vec(r))]
            if len(x2) == 2 and len(y2) == 2:
                best = (x2, y2)
        assert best, (X, Y)
        X, Y = best
        # direction of the x axis: along the period close to the facing ends
        y0 = pos(Y[0][1]) - pos(Y[0][0])
        cand = [(a, b) for a in range(-2, 3) for b in range(-2, 3) if (a, b) != (0, 0)]
        U = min(
            cand,
            key=lambda n: np.hypot(*(np.array(n, float) @ S.G))
            + 10 * abs(np.cross(np.array(n, float) @ S.G, y0)) / np.hypot(*y0),
        )
        u = np.array(U, float) @ S.G
        ex = u / np.hypot(*u)
        R = np.array([ex, [-ex[1], ex[0]]])
        V = min(
            [n for n in cand if n[0] * U[1] != n[1] * U[0] and (R @ (np.array(n, float) @ S.G))[1] > 0],
            key=lambda n: (
                round((R @ (np.array(n, float) @ S.G))[1], 3),
                abs((R @ (np.array(n, float) @ S.G))[0] - np.hypot(*u) / 2),
            ),
        )
        M = np.array([U, V], int)
        assert abs(round(np.linalg.det(M))) == 1
        Mi = np.round(np.linalg.inv(M)).astype(int)
        s.M = M
        # centre: midpoint of the two spots with width d that are closest to each other vertically
        m0 = (pos(X[0][0]) + pos(X[0][1])) / 2
        m1 = (pos(X[1][0]) + pos(X[1][1])) / 2
        best = None
        for a in range(-3, 4):
            for b in range(-3, 4):
                z = R @ (m1 + np.array([a, b], float) @ S.G - m0)
                if abs(z[0]) < 0.02 and 0.9 < abs(z[1]) < 1.45:
                    best = (
                        (a, b)
                        if best is None or abs(z[1]) < abs((R @ (m1 + np.array(best, float) @ S.G - m0))[1])
                        else best
                    )
        assert best is not None
        m1b = m1 + np.array(best, float) @ S.G
        O = (m0 + m1b) / 2
        s.R, s.O = R, O
        # new nodes: positions in the frame, periods U,V
        S.P = (S.P - O) @ R.T
        S.G = M @ S.G @ R.T
        S.F = [(c, [(i,) + tuple(np.array([a, b]) @ Mi) for i, a, b in p]) for c, p in S.F]
        S.edges = [(u_, v_) + tuple(np.array([a, b]) @ Mi) + (k,) for u_, v_, a, b, k in S.edges]
        s.sp = {}
        w = S.G[0][0] / 2
        v = S.G[1][1]
        h = d / 2
        y = abs((R @ (m0 - O))[1])
        xs = sorted(abs((R @ (pos0 - O))[0]) for pos0 in [])
        s.w, s.v = w, v
        conv = lambda t: (t[0],) + tuple(np.array(t[1:]) @ Mi)
        near = [tuple(conv(t) for t in q) for q in X]
        far = [tuple(conv(t) for t in q) for q in Y]
        pp = lambda t: S.P[t[0]] + np.array(t[1:], float) @ S.G

        # express the special nodes: node position = target - (a,b) periods
        def reg(t, name):
            s.sp[t[0]] = (name, t[1], t[2])

        for q in near:
            for t in q:
                p = pp(t)
                ok = False
                for a in range(-3, 4):
                    for b in range(-3, 4):
                        z = p + a * S.G[0] + b * S.G[1]
                        for name, (sx, sy) in (("A", (1, 1)), ("A2", (-1, 1)), ("B", (-1, -1)), ("B2", (1, -1))):
                            if abs(z[0] - sx * h) < 0.02 and abs(z[1] - sy * y) < 0.02 and not ok:
                                reg((t[0], t[1] + a, t[2] + b), name)
                                ok = True
                assert ok, ("near", p)
        for q in far:
            for t in q:
                p = pp(t)
                ok = False
                for a in range(-3, 4):
                    for b in range(-3, 4):
                        z = p + a * S.G[0] + b * S.G[1]
                        if abs(z[1]) < 0.02 and 0.5 < abs(z[0]) < w and not ok:
                            reg(
                                (t[0], t[1] + a, t[2] + b),
                                (
                                    ("E" if abs(z[0]) < w - 0.25 else "F")
                                    if z[0] > 0
                                    else ("C" if abs(z[0]) < w - 0.25 else "C2")
                                ),
                            )
                            ok = True
                assert ok, ("far", p)
        assert sorted(x[0] for x in s.sp.values()) == ["A", "A2", "B", "B2", "C", "C2", "E", "F"], s.sp
        e = [S.P[i] + np.array(q[1:], float) @ S.G for i, q in s.sp.items() if q[0] == "E"][0]
        s.X0 = e[0] + h
        s.w0 = w
        s.S = S
        s.free = [i for i in range(len(S.P)) if i not in s.sp]
        s.idx = {i: 2 + 2 * k for k, i in enumerate(s.free)}
        s.n = 2 + 2 * len(s.free)

    def reindex(s):
        s.free = [i for i in range(len(s.S.P)) if i not in s.sp]
        s.idx = {i: 2 + 2 * k for k, i in enumerate(s.free)}
        s.n = 2 + 2 * len(s.free)

    def start(s):
        z = np.zeros(s.n)
        z[0] = s.X0
        z[1] = s.w0
        z[2:] = s.S.P[s.free].ravel()
        return z

    def place(s, z, d, jac=False):
        """positions, periods (and derivatives as dict node -> (dX, dw) for the special ones)"""
        X, w = z[0], z[1]
        h = d / 2
        y = np.sqrt(1 - X * X)
        q = np.sqrt(1 - (w - X) ** 2)
        v = y + q
        G = np.array([[2 * w, 0], [w, v]])
        P = np.zeros((len(s.S.P), 2))
        P[s.free] = z[2:].reshape(-1, 2)
        yX = -X / y
        qX = (w - X) / q
        qw = -(w - X) / q
        vX = yX + qX
        vw = qw
        dG = np.array([[[0, 0], [0, vX]], [[2, 0], [1, vw]]])  # dG[var][period]
        T = {
            "A": ((h, y), (0, yX)),
            "A2": ((-h, y), (0, yX)),
            "B": ((-h, -y), (0, -yX)),
            "B2": ((h, -y), (0, -yX)),
            "E": ((X - h, 0), (1, 0)),
            "F": ((X + h, 0), (1, 0)),
            "C": ((h - X, 0), (-1, 0)),
            "C2": ((-h - X, 0), (-1, 0)),
        }
        D = {}
        for i, (name, a, b) in s.sp.items():
            t, tx = T[name]
            P[i] = np.array(t) - a * G[0] - b * G[1]
            D[i] = (np.array(tx, float) - a * dG[0][0] - b * dG[0][1], -a * dG[1][0] - b * dG[1][1])
        return P, G, dG, D


EXACT = {
    ("F", "A"),
    ("E", "B"),
    ("F", "B2"),
    ("E", "A2"),
    ("A2", "C2"),
    ("B2", "C"),
    ("C", "A"),
    ("C2", "B"),
}  # pairs at distance exactly 1 (near in one cell, far in the next)
EX6 = {("B", "B2"), ("A", "A2"), ("C", "C2"), ("E", "F")}


def constraints(fr, z, d, near_tol=0.12, far_tol=0.12):
    """rows (node lists with weights, unit vector, slack): derivative of the distance and present slack of every close pair; the exact pairs of the frame are left out"""
    S = fr.S
    P, G, dG, D = fr.place(z, d)
    rows = []
    polys = [S.poly(k, P, G) for k in range(len(S.F))]
    name = lambda t: (fr.sp[t[0]][0], t[1] - fr.sp[t[0]][1], t[2] - fr.sp[t[0]][2]) if t[0] in fr.sp else None

    def exact(t1, t2):
        a, b = name(t1), name(t2)
        if a is None or b is None:
            return False
        return (a[0], b[0]) in EXACT or (b[0], a[0]) in EXACT or (a[0], b[0]) in EX6 or (b[0], a[0]) in EX6

    for i, (c, p) in enumerate(S.F):
        lim = 1.0 if c >= 0 else d
        q = polys[i]
        n = len(p)
        W = q[:, None] - q[None]
        L = np.sqrt((W**2).sum(-1))
        for u, v in np.argwhere(L > lim - near_tol * lim):
            if u < v and not (exact(p[u], p[v]) and abs(L[u, v] - lim) < 1e-6):
                rows.append(([(p[u], 1.0), (p[v], -1.0)], -W[u, v] / L[u, v], lim - L[u, v], lim))
        for j, (c2, r) in enumerate(S.F):
            if c2 != c:
                continue
            for a in range(-3, 4):
                for b in range(-3, 4):
                    if i == j and (a, b) == (0, 0):
                        continue
                    sh = a * G[0] + b * G[1]
                    o = polys[j] + sh
                    if np.hypot(*(q.mean(0) - o.mean(0))) > lim + 1.35:
                        continue
                    e = np.roll(o, -1, 0) - o
                    W = q[:, None] - o[None]
                    t = np.clip((W * e[None]).sum(-1) / (e**2).sum(-1)[None], 0, 1)
                    W = W - t[..., None] * e[None]
                    L = np.sqrt((W**2).sum(-1))
                    m = len(r)
                    for u, v in np.argwhere(L < lim + far_tol * lim):
                        t1 = p[u]
                        t2 = (r[v][0], r[v][1] + a, r[v][2] + b)
                        r3 = r[(v + 1) % m]
                        t3 = (r3[0], r3[1] + a, r3[2] + b)
                        k = t[u, v]
                        if (
                            k < 1e-9 and exact(t1, t2) and abs(L[u, v] - lim) < 1e-6
                        ):  # the side leaves the contact point: it has to turn away
                            g = (W[u, v] * e[v]).sum() / lim / np.hypot(*e[v])
                            rows.append(("turn", t1, t2, t3, -g, W[u, v], e[v], lim))
                            continue
                        if k > 1 - 1e-9 and exact(t1, t3) and abs(L[u, v] - lim) < 1e-6:
                            g = (W[u, v] * e[v]).sum() / lim / np.hypot(*e[v])
                            rows.append(("turn", t1, t3, t2, g, W[u, v], -e[v], lim))
                            continue
                        rows.append(([(t1, 1.0), (t2, k - 1), (t3, -k)], W[u, v] / L[u, v], L[u, v] - lim, lim))
    return rows, P, G, dG, D


def matrix(fr, rows, z, G, dG, D):
    I = []
    J = []
    K = []
    sl = []
    sc = []
    n = 0
    turns = []
    for r in rows:
        if r[0] == "turn":
            turns.append(r)
            _, x, b0, c0, f, W, e, lim = r
            le = np.hypot(*e)
            gx = -e / (lim * le)
            gc = -(W / le - (W @ e) * e / le**3) / lim
            T = [(x, gx), (c0, gc), (b0, -gx - gc)]
            s = f
            cf = KAPPA
        else:
            T, g, s, lim = r
            T = [(t, k * g) for t, k in T]
            cf = 1.0
        for (i, a, b), k in T:
            if i in fr.idx:
                c = fr.idx[i]
                I += [n, n]
                J += [c, c + 1]
                K += [k[0], k[1]]
                q0 = a * dG[0][0] + b * dG[0][1]
                q1 = a * dG[1][0] + b * dG[1][1]
            else:
                q0 = D[i][0] + a * dG[0][0] + b * dG[0][1]
                q1 = D[i][1] + a * dG[1][0] + b * dG[1][1]
            I += [n, n]
            J += [0, 1]
            K += [k @ q0, k @ q1]
        sl.append(s)
        sc.append(cf)
        n += 1
    return csr_matrix((K, (I, J)), shape=(n, fr.n)), np.array(sl), turns, np.array(sc)


KAPPA = 60.0  # an angle of KAPPA*m (radians) counts like a distance margin m


def turnmargin(turns):
    return min([t[4] for t in turns], default=9)


def step(fr, z, ds, tr, smooth=2e-4, bend=0.02):
    """one linear programme: largest margin m over all d in ds, border points stay near the middle of their neighbours"""
    A = []
    b = []
    cf = []
    tm = 9
    for d in ds:
        rows, P, G, dG, D = constraints(fr, z, d)
        M, s, t, q = matrix(fr, rows, z, G, dG, D)
        A.append(M)
        b.append(s)
        cf.append(q)
        tm = min(tm, turnmargin(t))
    from scipy.sparse import vstack, hstack, csr_matrix as C

    A = vstack(A).tocsr()
    b = np.concatenate(b)
    cf = np.concatenate(cf)
    n = fr.n
    S = fr.S
    I = []
    J = []
    K = []
    rhs = []
    k = 0
    P, G, _, _ = fr.place(z, ds[0])
    ns = 0
    # |second difference| <= s_j, penalised
    Q = []
    for u, v, a, bb, ids in S.edges:
        ch = [(u, 0, 0)] + [(i, 0, 0) for i in ids] + [(v, a, bb)]
        for j in range(1, len(ch) - 1):
            Q.append((ch[j - 1], ch[j], ch[j + 1]))
    m = len(Q)
    rowsI = []
    rowsJ = []
    rowsK = []
    rr = []
    r = 0
    for j, (l, c, h) in enumerate(Q):
        pl = [P[t[0]] + t[1] * G[0] + t[2] * G[1] for t in (l, c, h)]
        w = pl[0] + pl[2] - 2 * pl[1]
        for x in (0, 1):
            for sg in (1, -1):
                for t, kf in ((l, 1), (c, -2), (h, 1)):
                    if t[0] in fr.idx:
                        rowsI.append(r)
                        rowsJ.append(fr.idx[t[0]] + x)
                        rowsK.append(sg * kf)
                rowsI.append(r)
                rowsJ.append(n + 1 + 2 * j + x)
                rowsK.append(-1.0)
                rr.append(-sg * w[x])
                r += 1
    nv = n + 1 + 2 * m
    A1 = hstack([-A, C(cf[:, None]), C((len(b), 2 * m))])
    A2 = C((rowsK, (rowsI, rowsJ)), shape=(r, nv))
    AA = vstack([A1, A2]).tocsr()
    bbv = np.r_[b, rr]
    c = np.zeros(nv)
    c[n] = -1
    c[n + 1 :] = smooth
    bd = [(-tr, tr)] * n + [(None, 0.02)] + [(0, None)] * (2 * m)
    R = linprog(c, A_ub=AA, b_ub=bbv, bounds=bd, method="highs")
    if R.x is None:
        return None, None, tm
    return R.x[:n], R.x[n], tm


def margin(fr, z, ds):
    m = 9
    tm = 9
    for d in ds:
        rows, P, G, dG, D = constraints(fr, z, d)
        m = min(m, min(r[4] / KAPPA if r[0] == "turn" else r[2] for r in rows))
        tm = min(tm, turnmargin([r for r in rows if r[0] == "turn"]))
    return m, tm


def optimise(fr, z, ds, it=30, tr=0.02, smooth=2e-4, verb=True):
    m, tm = margin(fr, z, ds)
    for k in range(it):
        dz, pm, t = step(fr, z, ds, tr, smooth)
        if dz is None:
            tr /= 2
            continue
        m2, t2 = margin(fr, z + dz, ds)
        if verb:
            print(
                "  step %d margin %.3e -> %.3e (model %.3e) turn %.3f trust %.4f" % (k, m, m2, pm, t2, tr), flush=True
            )
        if m2 > m - 1e-9 or (m2 > m - 0.1 * tr * tr * 10 and k < 4):
            z = z + dz
            done = m2 - m < 1e-7 and tr < 1e-3
            m = m2
            tr = min(0.03, tr * 1.4) if pm - m2 < 0.3 * abs(pm - m) + 1e-7 else tr * 0.7
        else:
            tr *= 0.35
            done = False
        if tr < 1e-6 or done:
            break
    return z, m


if __name__ == "__main__":
    f, out, d1 = sys.argv[1], sys.argv[2], float(sys.argv[3])
    d2 = float(sys.argv[4]) if len(sys.argv) > 4 else d1
    h = float(sys.argv[5]) if len(sys.argv) > 5 else 0.06
    it = int(sys.argv[6]) if len(sys.argv) > 6 else 25
    d0 = float(open(f).read().split()[-1])
    S = Pat(f)
    fr = Frame(S, d0)
    fr.S = S.resample(h)
    fr.reindex()
    z = fr.start()
    print("frame: X %.5f w %.5f, %d nodes, %d free variables" % (z[0], z[1], len(fr.S.P), fr.n))
    t = time.time()
    ds = [d1] if d1 == d2 else [d1, (d1 + d2) / 2, d2]
    z, m = optimise(fr, z, ds, it)
    print("d %.6f .. %.6f: margin %.4e, X %.6f w %.6f  (%.0f s)" % (d1, d2, m, z[0], z[1], time.time() - t))
    np.savez(out, z=z, d=np.array([d1, d2]), m=m)
