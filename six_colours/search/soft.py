"""soft.py : best trade-off between blank area and conflicts for the six-colour row pattern.  J = blank + lam*conf; lam = None: no blanks at all, conf is minimised."""

import sys, ctypes, numpy as np
from scipy.optimize import minimize
import prof

L = ctypes.CDLL("./libsoft.so")
D = ctypes.POINTER(ctypes.c_double)
L.conf.restype = ctypes.c_double
L.conf.argtypes = [
    ctypes.c_int,
    D,
    D,
    ctypes.c_int,
    D,
    D,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_int,
    ctypes.c_int,
    D,
    D,
    D,
    D,
]
p = lambda a: a.ctypes.data_as(D)


def conf(xb, B, xf, F, w, H, d0, N=6000, th=6):
    gB = np.zeros(len(xb))
    gF = np.zeros(len(xf))
    gH = np.zeros(1)
    pt = np.zeros(3)
    xb, B, xf, F = [np.ascontiguousarray(a, float) for a in (xb, B, xf, F)]
    v = L.conf(len(xb), p(xb), p(B), len(xf), p(xf), p(F), w, H, d0, N, th, p(gB), p(gF), p(gH), p(pt))
    return v, gB, gF, gH[0], pt


def grid(a, b, fa, fb, big, gr=1.25):
    """points from a to b, first step fa at a and fb at b, growing by gr up to big"""
    l = b - a
    s = []
    t = []
    x = y = 0.0
    p_ = min(fa or big, l / 3)
    q_ = min(fb or big, l / 3)
    while x + y + p_ + q_ < l:
        if x <= y:
            x += p_
            s.append(x)
            p_ = min(big, p_ * gr)
        else:
            y += q_
            t.append(y)
            q_ = min(big, q_ * gr)
    r = l - x - y
    if r > 0.5 * min(p_, q_) or not s:
        s.append(x + r / 2)
    return np.array([a] + [a + z for z in s] + [b - z for z in t[::-1]] + [b])


class Model:
    def __init__(m, w, d0, lam, fine=2e-4, big=0.012, N=6000):
        m.w, m.d0, m.lam, m.N = w, d0, lam, N
        h = m.h = w / 2
        e = d0 / 2
        # base: u = x - d0/2 > 0 ; partner -u. special point u = d0/2 (seam of the lower tiles; partner = seam of the upper tiles, two values)
        u = np.concatenate([grid(0, e, 0.0008, fine, 0.0015)[:-1], [e], grid(e, h, fine, big, big)[1:]])
        m.u = u
        m.k = int(np.argmin(abs(u - e)))
        xp = e + u
        xm = e - u
        m.nu = len(u)
        # nodes: plus side, minus side (u>0), and the second value at the seam
        X = list(xp) + [x if x >= -1e-13 else x + w for x in xm]
        X[m.nu + m.k] = 0.0
        X.append(w)
        X = np.array(X)
        X[m.nu - 1] = e + h
        X[2 * m.nu - 1] = e + h  # u = h is its own partner
        m.X = X
        m.keep = np.ones(len(X), bool)
        m.keep[m.nu] = False
        m.keep[2 * m.nu - 1] = False  # u=0 and u=h: one node each
        m.ob = np.argsort(np.where(m.keep, X, 9))
        m.ob = m.ob[: m.keep.sum()]
        m.xb = X[m.ob]
        v = np.concatenate([grid(0, h, fine, fine, big)])
        m.v = v
        m.nv = len(v)
        m.xf = np.concatenate([v, h + v[1:]])
        m.n = (
            m.nu + (m.nu + 1) + m.nv + m.nv + 1
        )  # b(u), gaps base (one per u plus second seam value), F on (0,h], gaps wave (per v plus second), H

    def unpack(m, z):
        nu, nv = m.nu, m.nv
        b = z[:nu]
        g = z[nu : 2 * nu + 1]
        f = z[2 * nu + 1 : 2 * nu + 1 + nv]
        gw = z[2 * nu + 1 + nv : 2 * nu + 1 + 2 * nv]
        H = z[-1]
        bb = b.copy()
        bb[0] = g[0] / 2
        bb[-1] = g[nu - 1] / 2
        full = np.concatenate([bb, g[:nu] - bb, [g[nu] - bb[m.k]]])
        B = full[m.ob]
        # f[0] is not used (value at 0 comes from the pair with h); gw[0]: pair (0,h), gw[-1]: pair (w,h)
        Fl = f.copy()
        Fl[0] = H - f[-1] - gw[0]
        Fr = H - f[1:] - gw[1:]
        Fr[-1] = H - f[-1] - gw[-1]
        F = np.concatenate([Fl, Fr])
        return B, F, H, g, gw

    def tw(m, x):
        d = np.diff(x)
        t = np.zeros(len(x))
        t[:-1] += d / 2
        t[1:] += d / 2
        return t

    def J(m, z):
        B, F, H, g, gw = m.unpack(z)
        nu, nv = m.nu, m.nv
        c, gB, gF, gH, pt = conf(m.xb, B, m.xf, F, m.w, H, m.d0, m.N)
        a = m.tw(m.xb) @ (-B) + m.tw(m.xf) @ F
        bl = 1 - 2 * a / (m.w * H)
        lam = m.lam if m.lam else 1.0
        cb = 1.0 if m.lam else 0.0
        dB = lam * gB + cb * 2 * m.tw(m.xb) / (m.w * H)
        dF = lam * gF - cb * 2 * m.tw(m.xf) / (m.w * H)
        dH = lam * gH + cb * 2 * a / (m.w * H * H)
        G = np.zeros(m.n)
        full = np.zeros(2 * nu + 1)
        full[m.ob] = dB
        for i in (0,):
            pass
        G[:nu] += full[:nu] - full[nu : 2 * nu]
        G[nu : 2 * nu] += full[nu : 2 * nu]
        G[2 * nu] += full[2 * nu]
        G[m.k] -= full[2 * nu]
        G[nu] += 0.5 * (full[0] - full[nu]) + 0
        G[2 * nu - 1] += 0.5 * (full[nu - 1] - full[2 * nu - 1])
        G[0] = 0
        G[nu - 1] = 0
        o = 2 * nu + 1
        dl = dF[:nv]
        dr = dF[nv:]  # dr[i] belongs to h+v[i+1]
        G[o : o + nv] += dl
        G[o] = 0
        G[o + nv - 1] -= dl[0]
        G[o + nv] -= dl[0]
        dH += dl[0]
        G[o + 1 : o + nv] -= dr
        G[o + nv + 1 : o + 2 * nv] -= dr
        dH += dr.sum()
        G[-1] = dH
        m.last = (c, bl, pt)
        return lam * c + cb * bl, G

    def bounds(m):
        nu, nv = m.nu, m.nv
        z = 0.0 if m.lam else 0.0
        up = None if m.lam else 0.0
        return [(None, None)] * nu + [(0.0, up)] * (nu + 1) + [(None, None)] * nv + [(0.0, up)] * nv + [(None, None)]

    def start(m, Bf, Ff, H):
        """from functions B(x), F(x) on [0,w]"""
        z = np.zeros(m.n)
        nu, nv = m.nu, m.nv
        xp = m.d0 / 2 + m.u
        xm = m.X[nu : 2 * nu]
        bp = Bf(np.minimum(xp, m.w))
        bm = Bf(xm)
        g = np.maximum(bp + bm, 0)
        g[0] = 2 * max(bp[0], 0)
        g[-1] = 0
        z[:nu] = np.where(bp + bm > 0, bp, (bp - bm) / 2)
        z[nu : 2 * nu] = g
        z[2 * nu] = max(0, bp[m.k] + Bf(np.array([m.w]))[0])
        o = 2 * nu + 1
        a = Ff(m.v)
        b = Ff(m.h + m.v)
        q = np.maximum(0, H - a - b)
        z[o : o + nv] = np.where(a + b < H, a, (a + H - b) / 2)
        z[o + nv : o + 2 * nv] = q
        z[o + nv] = max(0, H - Ff(np.array([m.h]))[0] - Ff(np.array([0.0]))[0])
        z[-1] = H
        return z

    def solve(m, z, it=2000, scale=None):
        # scaled variables; the objective is multiplied so that the numbers are of order one
        S = 1e5 if m.lam else 1e7
        s = 1e-3
        bd = [(None if a is None else a / s, None if b is None else b / s) for a, b in m.bounds()]
        if not m.lam:
            z = z.copy()
            nu, nv = m.nu, m.nv
            z[nu : 2 * nu + 1] = 0
            z[2 * nu + 1 + nv : 2 * nu + 1 + 2 * nv] = 0
        f = lambda y: (lambda v: (S * v[0], S * s * v[1]))(m.J(y * s))
        r = minimize(
            f,
            z / s,
            jac=True,
            method="L-BFGS-B",
            bounds=bd,
            options=dict(maxiter=it, maxfun=2 * it, maxcor=40, ftol=1e-13, gtol=1e-9),
        )
        z = r.x * s
        m.J(z)
        return z, r


if __name__ == "__main__":
    w, H, d0 = prof.w, prof.H, prof.d0
    Bf = lambda x: np.interp(x, prof.B[:, 0], prof.B[:, 1])
    Ff = lambda x: np.interp(x, prof.F[:, 0], prof.F[:, 1])
    v = conf(prof.B[:, 0], prof.B[:, 1], prof.F[:, 0], prof.F[:, 1], w, H, d0, 20000)
    print("published pattern: conflict rate", v[0], v[4])
    m = Model(w, d0, 56.0)
    z = m.start(Bf, Ff, H)
    f, G = m.J(z)
    print("variables", m.n, "start J %.4e conf %.3e blank %.4e" % (f, m.last[0], m.last[1]))
    rng = np.random.default_rng(1)
    z1 = z + 1e-4 * abs(rng.normal(size=m.n))
    f0, G = m.J(z1)
    d = rng.normal(size=m.n)
    e = 1e-7
    print("gradient test", (m.J(z1 + e * d)[0] - m.J(z1 - e * d)[0]) / 2 / e, G @ d)
