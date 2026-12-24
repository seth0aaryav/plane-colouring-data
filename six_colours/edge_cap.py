"""edge_cap.py : the number of edges of a smallest counterexample, and the arithmetic of the vertex bound.

A graph that needs seven colours and has the least number of vertices, padded to n points, has m unit distances with
    4 L_k(m) <= C(m) for every k from 4 to n,
    L_k(z) = (6 z (k)_2/(n)_2 - (266/9)(k-2)) (n)_4/(k)_4,   C(m) = n(n-1) + m - 2 m^2/n
(Magic, "Six colors on finite point sets", page 5, after O'Neill, Kirkby, Astra and Fable). C - 4 L_k decreases in m,
so m < cap(n), the smallest m with C(m) < 4 L_k(m) for some k. Whole numbers only, every k from 4 to 6000 is tried.
The bound for the vertices is n b + cap(n) p < 1 with the blank share b and the clash rate p of the tiling.
"""

from fractions import Fraction as F


def ff(a, j):
    r = 1
    for i in range(j):
        r *= a - i
    return r


def works(n, m):
    """a k with C(m) < 4 L_k(m), or None; both sides are multiplied by the positive number 9 n (k)_4 (n)_2"""
    n2, n4 = ff(n, 2), ff(n, 4)
    c = 9 * n2 * (n * n * (n - 1) + n * m - 2 * m * m)
    for k in range(4, min(n, 6000) + 1):
        if ff(k, 4) * c < 4 * n * n4 * (54 * m * ff(k, 2) - 266 * (k - 2) * n2):
            return k


def cap(n):
    lo, hi = 0, 200 * n
    assert works(n, hi) and not works(n, lo)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if works(n, mid) else (mid, hi)
    return hi, works(n, hi)


if __name__ == "__main__":
    for n, known in ((20778, 996975), (21178, 1023160), (21222, 1026051)):
        c, k = cap(n)
        print("n = %d: cap %d with k = %d, published %d, %s" % (n, c, k, known, "same" if c == known else "DIFFERENT"))
    # blank share, exact, from clash_intervals; upper bound for the clash rate, from clash_closed_form.py
    for name, b, p, ns in (("vertices_25148.six", F(5171103882103624, 204819322231520184618), F(28249131214, 10**17), (25148, 25149)),
                           ("vertices_25352.six", F(5348362924636441, 204845104932014133236), F(25873907004, 10**17), (25352, 25353)),
                           ("vertices_25353.six", F(5348806447304309, 204845104932014133236), F(25869018230, 10**17), (25353, 25354))):
        print("%s: b = %.12e, p <= %.12e" % (name, b, p))
        for n in ns:
            c, k = cap(n)
            t = n * b + c * p
            print("n = %d: cap %d with k = %d, n b + cap p = %.8f, below 1: %s" % (n, c, k, t, t < 1))
