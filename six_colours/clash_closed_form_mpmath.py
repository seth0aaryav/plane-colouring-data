"""clash_closed_form_mpmath.py file.six [bits] : the closed form of clash_closed_form.py evaluated with a different
interval library (mpmath.iv instead of Arb). Same integer case distinctions, different real arithmetic."""

import sys, time
import mpmath
from mpmath import iv, libmp
import clash_closed_form as clash
from sixio import load

prec = int(sys.argv[2]) if len(sys.argv) > 2 else 200
iv.prec = prec


def _atan_iv(x):
    """enclosure of atan over the interval x (atan is increasing); endpoints rounded outward and widened"""
    a, b = x._mpi_
    old = mpmath.mp.prec
    mpmath.mp.prec = prec + 60
    lo = mpmath.mp.make_mpf(libmp.mpf_atan(a, prec + 30, "f"))
    hi = mpmath.mp.make_mpf(libmp.mpf_atan(b, prec + 30, "c"))
    eps = mpmath.ldexp(1, -prec)
    lo2 = lo - abs(lo) * eps
    hi2 = hi + abs(hi) * eps
    r = iv.mpf([lo2, hi2])
    mpmath.mp.prec = old
    return r


class IV(object):
    __slots__ = ("v",)

    def __init__(self, v):
        self.v = v

    @staticmethod
    def _u(o):
        return o.v if isinstance(o, IV) else iv.mpf(o)

    def __add__(s, o):
        return IV(s.v + IV._u(o))

    __radd__ = __add__

    def __sub__(s, o):
        return IV(s.v - IV._u(o))

    def __rsub__(s, o):
        return IV(IV._u(o) - s.v)

    def __mul__(s, o):
        return IV(s.v * IV._u(o))

    __rmul__ = __mul__

    def __truediv__(s, o):
        return IV(s.v / IV._u(o))

    def __rtruediv__(s, o):
        return IV(IV._u(o) / s.v)

    def __neg__(s):
        return IV(-s.v)

    def __abs__(s):
        return IV(abs(s.v))

    def sqrt(s):
        return IV(iv.sqrt(s.v))

    def log(s):
        return IV(iv.log(s.v))

    def atan(s):
        return IV(_atan_iv(s.v))


class Shim(object):
    def __call__(self, x, *a):
        return IV(iv.mpf(x))

    @staticmethod
    def atan2(y, x):
        if x.v.a > 0:
            return IV(_atan_iv((y / x).v))
        if y.v.a > 0:
            return IV(iv.pi / 2 - _atan_iv((x / y).v))
        if y.v.b < 0:
            return IV(-iv.pi / 2 - _atan_iv((x / y).v))
        raise ValueError("atan2 shim: undecidable quadrant")

    @staticmethod
    def pi():
        return IV(iv.pi)


clash.arb = Shim()
clash.A = lambda n: IV(iv.mpf(int(n)))
clash.QUARTER = IV(iv.mpf(1) / 4)
clash.HALF = IV(iv.mpf(1) / 2)
clash.THREEQ = IV(iv.mpf(3) / 4)

path = sys.argv[1]
D, U, W, perm, polys = load(path)
det = U[0] * W[1] - U[1] * W[0]
pairs, R = clash.tile_pairs(D, U, W, perm, polys)
tot = IV(iv.mpf(0))
t0 = time.time()
for k, k2, i, j in pairs:
    P = polys[k][1]
    sx = i * U[0] + j * W[0]
    sy = i * U[1] + j * W[1]
    Q = [(x + sx, y + sy) for (x, y) in polys[k2][1]]
    mode = "out" if (k2 == k and i == 0 and j == 0) else "in"
    try:
        val = clash.pair_integral(P, Q, D, mode)[0]
    except clash.OriginInside:
        val = clash.pair_integral(P, Q, D, "out")[0]
    tot = tot + val
    print(
        "pair %2d -> (%2d,%2d,%2d) %s  I in [%s, %s]"
        % (
            k,
            k2,
            i,
            j,
            mode,
            mpmath.nstr(mpmath.mp.make_mpf(val.v._mpi_[0]), 22),
            mpmath.nstr(mpmath.mp.make_mpf(val.v._mpi_[1]), 22),
        ),
        flush=True,
    )
cell = clash.A(abs(det)) / (D * D)
p = tot / (2 * IV(iv.pi) * cell)
print("time %.0f s" % (time.time() - t0))
mpmath.mp.prec = prec + 60
plo = mpmath.mp.make_mpf(p.v._mpi_[0])
phi = mpmath.mp.make_mpf(p.v._mpi_[1])
print("p in [%s, %s]" % (mpmath.nstr(plo, 34), mpmath.nstr(phi, 34)))
print("width", mpmath.nstr(phi - plo, 5))
M = int(mpmath.floor(1 / phi))
print("largest M with M*p < 1 :", M, "  check", phi * M < 1, "  (M+1)*p > 1", plo * (M + 1) > 1)
