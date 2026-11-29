"""
Cut a mono-pair gadget to the lens L = D(c, R) n D(c', R), with c = t e^{i theta/2}, c' = t e^{-i theta/2},
theta = 2 arcsin(9/16) (so sin(theta/2) = 9/16, cos(theta/2) = 5 sqrt7/16).

Copy 1 of the spindle is the gadget in L; copy 2 is its rotation by theta about the origin, which maps D(c', R) onto
D(c, R). So both copies lie in D(c, R). Points are selected in floating point with a 1e-9 margin inward; the final
union's containment in D(c, R) is re-checked exactly by tools/union4h4.py --centre-t.

Usage: python -I tools/lens_gadget.py SUMSET.txt T R OUT.txt     (T like 4/32, R like 99/100)
"""
import sys
from fractions import Fraction
import numpy as np
HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__)); sys.path.insert(0, HERE)
from nh4 import fl


def main():
    src, t, R, out = sys.argv[1], Fraction(sys.argv[2]), Fraction(sys.argv[3]), sys.argv[4]
    rows = [l for l in open(src) if l.strip() and not l.startswith("#")]
    P = np.array([list(map(int, l.split())) for l in rows], dtype=np.int64)
    F = fl(P)
    ch, sh = 5 * 7 ** 0.5 / 16, 9 / 16
    c1 = np.array([float(t) * ch, float(t) * sh]); c2 = np.array([float(t) * ch, -float(t) * sh])
    r = float(R) - 1e-9
    keep = (np.hypot(*(F - c1).T) < r) & (np.hypot(*(F - c2).T) < r)
    G = P[keep]
    has0 = any((g == 0).all() for g in G); hasb = any((g == np.array([2304, 0, 0, 0, 0, 0, 0, 0])).all() for g in G)
    assert has0 and hasb, "lens misses a terminal"
    deg0 = int(np.sum(np.abs(np.hypot(*F[keep].T) - 1) < 1e-9))
    with open(out, "w") as f:
        f.write(f"# lens gadget from {src}: D(c,R) n D(c',R), c = t e^(+-i theta/2), t = {t}, R = {R}; {len(G)} points\n")
        f.write("# each line: x1 x3 x11 x33 y1 y3 y11 y33 ; x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592, same for y\n")
        f.write("".join(" ".join(map(str, g.tolist())) + "\n" for g in G))
    print(f"lens t = {t}, R = {R}: {len(G)} of {len(P)} points; points at distance 1 from the origin (its possible neighbours): {deg0}")


if __name__ == "__main__":
    main()
