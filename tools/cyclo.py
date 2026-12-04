"""
Exact arithmetic in the field of Heule and Przybocki's 449-vertex graph (arXiv:2611.28518).

The plane is identified with C, and every point is (1/49) * sum_{j=0}^{11} c_j xi^j with xi = e^{i pi/21}
(a primitive 42nd root of unity) and integers c_j - Heule and Przybocki's own representation. Coefficients are kept
reduced modulo the 42nd cyclotomic polynomial (degree 12, monic, integer), so each point has exactly one
representation and points can be compared and hashed as tuples of 12 integers.

Exact facts are decided in integer arithmetic only:
  * |v|^2 for a vector v is computed as v * conj(v) reduced mod Phi_42; v is a unit vector iff that equals 49^2;
  * a point x lies strictly inside the disk |x| < R iff |x|^2 < R^2, decided with rigorous interval arithmetic
    (mpmath.iv) on the exact real number |x|^2 = sum q_k cos(pi k/21).
The construction data (H21, its 84 unit vectors, the seed C14) are built from closed forms and then checked.
"""
from fractions import Fraction
import numpy as np
import sympy as sp

N, DEG, DEN = 42, 12, 49
_x = sp.symbols("x")
PHI = sp.Poly(sp.cyclotomic_poly(N, _x), _x)


def _reduce_poly(expr):
    """An exact rational function of x -> its 12 rational coefficients mod Phi_42."""
    num, den = sp.fraction(sp.together(expr))
    inv = sp.invert(sp.Poly(den, _x), PHI)
    r = (sp.Poly(num, _x) * inv).rem(PHI)
    co = [sp.Rational(0)] * DEG
    for (k,), c in r.terms():
        co[k] = sp.Rational(c)
    return co


def element(expr):
    """Closed form in x (= xi) -> tuple of 12 integers c with value (1/49) sum c_j xi^j; checks integrality."""
    co = _reduce_poly(expr)
    out = []
    for c in co:
        v = c * DEN
        assert v.q == 1, f"not in (1/49) Z[xi]: {expr}"
        out.append(int(v))
    return tuple(out)


# x^k mod Phi_42 for k = 0..2*DEG, integer vectors (Phi_42 is monic with integer coefficients)
XPOW = []
for _k in range(2 * N):
    r = sp.Poly(_x ** _k, _x).rem(PHI)
    v = [0] * DEG
    for (k,), c in r.terms():
        v[k] = int(c)
    XPOW.append(np.array(v, dtype=object))


def mul(a, b, den=DEN):
    """(a/den) * (b/den) as numerators over den (exact; asserts divisibility)."""
    acc = np.zeros(DEG, dtype=object)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    acc = acc + ai * bj * XPOW[i + j]
    out = []
    for c in acc:
        assert c % den == 0
        out.append(c // den)
    return tuple(int(c) for c in out)


def conj(a):
    """Complex conjugate: xi -> xi^{-1} = xi^{41}."""
    acc = np.zeros(DEG, dtype=object)
    for j, aj in enumerate(a):
        if aj:
            acc = acc + aj * XPOW[(N - j) % N]
    return tuple(int(c) for c in acc)


def norm2_num(a):
    """49^2 * |a/49|^2 as an integer coefficient vector (exact): a * conj(a) without dividing."""
    acc = np.zeros(DEG, dtype=object)
    ca = conj(a)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(ca):
                if bj:
                    acc = acc + ai * bj * XPOW[i + j]
    return tuple(int(c) for c in acc)


ONE49SQ = tuple([DEN * DEN] + [0] * (DEG - 1))


def is_unit(a):
    return norm2_num(a) == ONE49SQ


_ang = np.pi * np.arange(DEG) / 21
COS, SIN = np.cos(_ang), np.sin(_ang)


def to_float(P):
    """(n, 12) integer array -> (n, 2) float coordinates."""
    P = np.asarray(P, dtype=np.float64)
    return np.stack([P @ COS, P @ SIN], axis=1) / DEN


def rot_matrix(k):
    """Integer 12x12 matrix of multiplication by xi^k (a rotation by k*pi/21) on coefficient vectors."""
    M = np.zeros((DEG, DEG), dtype=np.int64)
    for j in range(DEG):
        M[:, j] = np.array(XPOW[j + k], dtype=np.int64)
    return M


def inside_disk(a, R):
    """Rigorous: is |a/49| < R (R a Fraction or string like '99/100')? Interval arithmetic on |a|^2."""
    import mpmath
    from mpmath import iv
    iv.dps = 60
    n2 = norm2_num(a)                      # 49^2 |a|^2 = sum n2_k xi^k, a real number
    s = iv.mpf(0)
    for k, c in enumerate(n2):
        if c:
            s += c * iv.cos(iv.pi * k / 21)  # the real part; the imaginary parts cancel exactly since |a|^2 is real
    R = Fraction(R)
    bound = iv.mpf(R.numerator) ** 2 / iv.mpf(R.denominator) ** 2 * DEN * DEN
    return bool((s < bound) is True or (s.b < bound.a))


x = _x
# H21 (Haugland): heptagon P_j (radius 1/(2 sin(pi/7)), angle 90 + 360j/7), heptagram {7/2} Q_j (radius
# 1/(2 sin(2pi/7)), angle 30 + 360j/7), heptagram {7/3} R_j (radius 1/(2 sin(3pi/7)), angle 150 + 360j/7).
# With xi = e^{i pi/21}: e^{2 pi i/7} = xi^6, e^{i pi/2} * e^{i pi/6} = xi^14, and 1/(2 sin t) = i/(e^{it} - e^{-it}).
P_H = [element(-x ** 3 / (x ** 6 - 1) * x ** (6 * j)) for j in range(7)]
Q_H = [element(x ** 20 / (x ** 12 - 1) * x ** (6 * j)) for j in range(7)]
R_H = [element(x ** 37 / (x ** 18 - 1) * x ** (6 * j)) for j in range(7)]
H21 = P_H + Q_H + R_H
C14 = Q_H + R_H


def sub(a, b):
    return tuple(p - q for p, q in zip(a, b))


def directions():
    """D = U u conj(U): the unit vectors b - a over adjacent pairs of H21, and their reflections."""
    U = set()
    for i, a in enumerate(H21):
        for j, b in enumerate(H21):
            if i != j and is_unit(sub(b, a)):
                U.add(sub(b, a))
    D = U | {conj(u) for u in U}
    return sorted(U), sorted(D)
