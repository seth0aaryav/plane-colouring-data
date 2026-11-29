"""
Exact arithmetic in the compositum K = Q(zeta84, sqrt5, sqrt11) (degree 96), which contains both
  * Shukla's coordinates  x + i y,  x, y in Q(sqrt3, sqrt5, sqrt11)   (sqrt3 = z^7 + z^-7, i = z^21), and
  * Heule-Przybocki's heptagon field Q(e^{i pi/21}) = Q(zeta42)        (zeta42 = z^2),
with z = zeta84 = e^{i pi/42}. So unit vectors of BOTH constructions can be used in one unit-distance graph.

Representation: a point is (1/DEN) * sum_{m,k} a[m,k] s_m z^k with integers a, k = 0..23 (reduced modulo the
84th cyclotomic polynomial, degree 24), s = (1, sqrt5, sqrt11, sqrt55), DEN = 96 * 49 = 4704. The elements
s_m z^k form a Q-basis of K, so every point has exactly one representation (96 integers, hashable).

Exact facts are decided in integer arithmetic: v is a unit vector iff v * conj(v) == DEN^2 (constant term).
Disk containment is decided with rigorous interval arithmetic (mpmath.iv). Floats are only a shortlist.
"""
import numpy as np
import sympy as sp

N, D24, NS, DEN = 84, 24, 4, 96 * 49
SQ = (1, 5, 11, 55)
_x = sp.symbols("x")
PHI = [int(c) for c in sp.Poly(sp.cyclotomic_poly(N, _x), _x).all_coeffs()[::-1]]  # low -> high, monic, len 25


def _xpow_table(upto):
    T = np.zeros((upto, D24), dtype=object)
    cur = [0] * D24; cur[0] = 1
    for j in range(upto):
        T[j] = cur
        # multiply cur by z, reduce z^24 = -sum_{i<24} PHI[i] z^i
        top = cur[-1]; nxt = [0] + cur[:-1]
        if top:
            nxt = [nxt[i] - top * PHI[i] for i in range(D24)]
        cur = nxt
    return T


XPOW = _xpow_table(2 * N)           # z^j for j < 168, as coefficient vectors
REDUCE = np.array(XPOW[: 2 * D24 - 1], dtype=object)   # rows j = 0..46
CONJ = np.array([XPOW[(N - k) % N] for k in range(D24)], dtype=object)  # z^k -> z^-k


def _cmul(a, b):
    """product of two Q(zeta84) coefficient vectors (object int arrays, len 24)."""
    conv = np.convolve(a, b)        # len 47, object dtype keeps exact ints
    return conv @ REDUCE


def mul(A, B):
    """A, B: (4, 24) object arrays (s-major). Exact product, same shape."""
    out = np.zeros((NS, D24), dtype=object)
    for m in range(NS):
        if not any(A[m]):
            continue
        for n in range(NS):
            if not any(B[n]):
                continue
            c = 1
            for bit, p in ((1, 5), (2, 11)):
                if m & n & bit:
                    c *= p
            out[m ^ n] += c * _cmul(A[m], B[n])
    return out


def conj(A):
    return np.array([np.asarray(A[m], dtype=object) @ CONJ for m in range(NS)], dtype=object)


def as_obj(v):
    return np.array(np.asarray(v).reshape(NS, D24).tolist(), dtype=object)


def norm2_num(v):
    """DEN^2 * |v/DEN|^2 as a (4, 24) object array (an element of K that is real)."""
    A = as_obj(v)
    return mul(A, conj(A))


def is_unit(v):
    n = norm2_num(v)
    target = np.zeros((NS, D24), dtype=object); target[0, 0] = DEN * DEN
    return all(int(x) == int(y) for x, y in zip(n.ravel(), target.ravel()))


_ang = np.pi * np.arange(D24) / 42
_S = np.sqrt(np.array(SQ, dtype=np.float64))
BASIS_C = (_S[:, None] * np.exp(1j * _ang)[None, :]).ravel()      # value of basis element (m, k)


def to_float(P):
    """(n, 96) integer array -> (n, 2) float coordinates."""
    Z = np.asarray(P, dtype=np.float64) @ BASIS_C / DEN
    return np.stack([Z.real, Z.imag], axis=1)


def _poly_from_shukla_coef(re, im, has_sqrt3):
    """(re + i im) * (sqrt3 if has_sqrt3) as a Q(zeta84) vector (object ints)."""
    v = np.zeros(D24, dtype=object)
    v[0] += re
    v += im * np.array(XPOW[21], dtype=object)
    if has_sqrt3:
        r3 = np.array(XPOW[7], dtype=object) + np.array(XPOW[77], dtype=object)
        v = _cmul(v, r3)
    return v


def from_shukla(a):
    """16 integers (Shukla / tools/udg.py format, denominator 96) -> 96 integers (denominator DEN)."""
    a = [int(t) for t in a]
    A = np.zeros((NS, D24), dtype=object)
    for mp in range(8):                      # Shukla basis bitmask over (3, 5, 11)
        re, im = a[mp], a[8 + mp]
        if re == 0 and im == 0:
            continue
        s = ((mp >> 1) & 1) | (((mp >> 2) & 1) << 1)   # my s index: bit0 = sqrt5, bit1 = sqrt11
        A[s] += _poly_from_shukla_coef(re, im, mp & 1)
    A *= DEN // 96
    return tuple(int(t) for t in A.ravel())


def from_hept(c):
    """12 integers (tools/cyclo.py format, denominator 49, basis zeta42^j) -> 96 integers (denominator DEN)."""
    A = np.zeros((NS, D24), dtype=object)
    for j, cj in enumerate(c):
        if cj:
            A[0] += int(cj) * np.array(XPOW[2 * j], dtype=object)
    A *= DEN // 49
    return tuple(int(t) for t in A.ravel())


def inside_disk(v, cx, cy, R, dps=60):
    """Rigorous: is |v/DEN - (cx + i cy)| < R? cx, cy, R are Fractions (or strings). Interval arithmetic."""
    from fractions import Fraction
    from mpmath import iv
    iv.dps = dps
    A = np.asarray(v, dtype=object).reshape(NS, D24)
    re, im = iv.mpf(0), iv.mpf(0)
    for m in range(NS):
        sm = iv.sqrt(SQ[m])
        for k in range(D24):
            c = int(A[m, k])
            if c:
                re += c * sm * iv.cos(iv.pi * k / 42)
                im += c * sm * iv.sin(iv.pi * k / 42)
    cx, cy, R = Fraction(cx), Fraction(cy), Fraction(R)
    dx = re / DEN - iv.mpf(cx.numerator) / cx.denominator
    dy = im / DEN - iv.mpf(cy.numerator) / cy.denominator
    d2 = dx * dx + dy * dy
    r2 = iv.mpf(R.numerator) ** 2 / iv.mpf(R.denominator) ** 2
    return bool(d2.b < r2.a)


def inside_rect(v, L, H, dps=60):
    """Rigorous: is v/DEN strictly inside the open rectangle |x| < L, |y| < H? (L, H Fractions) Interval arithmetic."""
    from fractions import Fraction
    from mpmath import iv
    iv.dps = dps
    A = np.asarray(v, dtype=object).reshape(NS, D24)
    re, im = iv.mpf(0), iv.mpf(0)
    for m in range(NS):
        sm = iv.sqrt(SQ[m])
        for k in range(D24):
            c = int(A[m, k])
            if c:
                re += c * sm * iv.cos(iv.pi * k / 42)
                im += c * sm * iv.sin(iv.pi * k / 42)
    L, H = Fraction(L), Fraction(H)
    re, im = abs(re / DEN), abs(im / DEN)
    return bool(re.b < iv.mpf(L.numerator) / L.denominator and im.b < iv.mpf(H.numerator) / H.denominator)
