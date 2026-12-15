"""Checks for the three-circle colouring of the open disk D_R of radius R about the origin.

Let p1 = (0, 1/sqrt3), p2 = (-1/2, -1/(2 sqrt3)), p3 = (1/2, -1/(2 sqrt3)) be the vertices of the unit
equilateral triangle centred at the origin, and C_i the unit circle about p_i. Colour 0 is the set of points
inside all three circles. Colour i (i = 1, 2, 3) is the set of points inside C_i only, together with the points
inside the two circles other than C_i only. Points on the circles are left uncoloured.

Part 1 (exact, in Q(sqrt3)). With R* = sqrt(4/3 - 1/sqrt3), the points q+ = (1/2, 1 - 1/(2 sqrt3)) and
q- = (-1/2, 1 - 1/(2 sqrt3)) lie on the circle |z| = R*, q+ lies on C_3 and q- on C_2, both lie strictly inside
C_1, and |q+ - q-| = 1. These are the two ends of the rim arc of the class "inside C_1 only".

Part 2 (explicit pair). For R > R* the points (-1/2, y) and (1/2, y), with
1 - 1/(2 sqrt3) < y < sqrt(R^2 - 1/4), are at distance exactly 1, lie in D_R, and both get colour 1.

Part 3 (random search). Random unit-distance pairs (x, x + u) with both points in D_R and at least EPS away
from every circle C_i; count the pairs whose two points get the same colour. This is a numerical test, not a
proof: no such pair should be found for R <= R*.

Usage: python -I check_three_circle.py [samples per radius, default 2000000]
"""
import sys
from fractions import Fraction as Fr

import numpy as np


class Q3:
    """Exact numbers a + b sqrt3 with rational a, b."""

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __eq__(self, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return self.a == o.a and self.b == o.b

    def sign(self):
        """Sign of a + b sqrt3, decided exactly."""
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0:
            return -1
        # opposite signs: compare a^2 with 3 b^2
        d = a * a - 3 * b * b
        if d == 0:
            return 0
        return (1 if a > 0 else -1) if d > 0 else (1 if b > 0 else -1)

    def __repr__(self):
        return f"{self.a} + {self.b}*sqrt3"


def sq(p, q):
    dx, dy = p[0] - q[0], p[1] - q[1]
    return dx * dx + dy * dy


def part1():
    s = Fr(1, 6)                       # 1/(2 sqrt3) = sqrt3/6
    p1 = (Q3(0), Q3(0, Fr(1, 3)))      # (0, 1/sqrt3) = (0, sqrt3/3)
    p2 = (Q3(Fr(-1, 2)), Q3(0, -s))
    p3 = (Q3(Fr(1, 2)), Q3(0, -s))
    Rs2 = Q3(Fr(4, 3), Fr(-1, 3))      # 4/3 - 1/sqrt3 = 4/3 - sqrt3/3
    qp = (Q3(Fr(1, 2)), Q3(1, -s))
    qm = (Q3(Fr(-1, 2)), Q3(1, -s))
    O = (Q3(0), Q3(0))
    checks = {
        "triangle sides are 1": sq(p1, p2) == 1 and sq(p2, p3) == 1 and sq(p3, p1) == 1,
        "|q+|^2 = |q-|^2 = 4/3 - 1/sqrt3": sq(qp, O) == Rs2 and sq(qm, O) == Rs2,
        "q+ on C_3 and q- on C_2": sq(qp, p3) == 1 and sq(qm, p2) == 1,
        "q+ outside C_2 and q- outside C_3": (sq(qp, p2) - 1).sign() > 0 and (sq(qm, p3) - 1).sign() > 0,
        "q+ and q- strictly inside C_1": (sq(qp, p1) - 1).sign() < 0 and (sq(qm, p1) - 1).sign() < 0,
        "|q+ - q-| = 1": sq(qp, qm) == 1,
    }
    ok = all(checks.values())
    for k, v in checks.items():
        print(f"  [{'ok' if v else 'FAIL'}] {k}")
    return ok


S3 = np.sqrt(3.0)
P = np.array([[0.0, 1 / S3], [-0.5, -0.5 / S3], [0.5, -0.5 / S3]])
RSTAR = np.sqrt(4 / 3 - 1 / S3)


def colour(z):
    """Colour of each point of z (shape (n, 2)), and the distance to the nearest circle C_i."""
    d = np.sqrt(((z[:, None, :] - P[None, :, :]) ** 2).sum(-1))   # (n, 3)
    inside = d < 1
    cnt = inside.sum(1)
    col = np.full(len(z), -1)
    col[cnt == 3] = 0
    one = cnt == 1
    col[one] = 1 + np.argmax(inside[one], 1)
    two = cnt == 2
    col[two] = 1 + np.argmin(inside[two], 1)
    return col, np.abs(d - 1).min(1)


def part2(R):
    lo, hi = 1 - 0.5 / S3, np.sqrt(R * R - 0.25)
    if hi <= lo:
        return None
    y = (lo + hi) / 2
    z = np.array([[-0.5, y], [0.5, y]])
    col, gap = colour(z)
    inD = (np.hypot(z[:, 0], z[:, 1]) < R).all()
    return (z, col, gap, inD)


def part3(R, n, eps, rng):
    r = R * np.sqrt(rng.random(n))
    a = 2 * np.pi * rng.random(n)
    x = np.stack([r * np.cos(a), r * np.sin(a)], 1)
    t = 2 * np.pi * rng.random(n)
    y = x + np.stack([np.cos(t), np.sin(t)], 1)
    keep = np.hypot(y[:, 0], y[:, 1]) < R
    x, y = x[keep], y[keep]
    cx, gx = colour(x)
    cy, gy = colour(y)
    good = (gx > eps) & (gy > eps) & (cx >= 0) & (cy >= 0)
    bad = good & (cx == cy)
    return int(good.sum()), int(bad.sum())


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2_000_000
    print("Part 1: exact identities at R* = sqrt(4/3 - 1/sqrt3) =", f"{RSTAR:.13f}")
    ok1 = part1()
    print("Part 2: explicit same-colour unit pair for R > R*")
    ok2 = True
    for R in (RSTAR + 1e-6, RSTAR + 1e-3, 0.9, 1.0):
        res = part2(R)
        if res is None:
            print(f"  R = {R:.7f}: no pair (unexpected)")
            ok2 = False
            continue
        z, col, gap, inD = res
        good = inD and col[0] == col[1] == 1 and abs(np.hypot(*(z[0] - z[1])) - 1) < 1e-15
        ok2 &= bool(good)
        print(f"  R = {R:.7f}: ({z[0][0]:+.1f}, {z[0][1]:.9f}) and ({z[1][0]:+.1f}, {z[1][1]:.9f}), colours "
              f"{col[0]}, {col[1]}, distance to nearest circle {gap.min():.2e} -> {'ok' if good else 'FAIL'}")
    print(f"Part 3: random unit-distance pairs, {n} samples per radius, points within 1e-9 of a circle skipped")
    rng = np.random.default_rng(20261215)
    ok3 = True
    for R in (0.5, 0.8, 0.86, RSTAR - 1e-4, RSTAR, RSTAR + 1e-3, 0.88, 0.9):
        tested, bad = part3(R, n, 1e-9, rng)
        expect_none = R <= RSTAR
        flag = (bad == 0) if expect_none else True
        ok3 &= flag
        print(f"  R = {R:.7f}: {tested} pairs tested, {bad} same-colour pairs"
              f"{'' if expect_none else ' (R > R*: such pairs exist)'}")
    print("RESULT:", "all checks passed" if (ok1 and ok2 and ok3) else "SOME CHECK FAILED")
    return 0 if (ok1 and ok2 and ok3) else 1


if __name__ == "__main__":
    sys.exit(main())
