"""
The arithmetic 4-colourings of Parts' gadget (30 Nov 2026, idea 113).

Every point of nH_m is z = x + iy in the ring R = O_K[1/3], K = Q(sqrt(-3), sqrt(33)). 2 splits in K into two primes
P, P' with residue field F_4, and every unit vector of H_m is a unit at both, so z -> (z mod P) in F_4 is a proper
4-colouring of the unit-distance graph on ALL of R (a unit vector never reduces to 0). Coordinates: with
w = (1 + sqrt(-3))/2 and eta = (1 + sqrt(33))/2, z = y0 + y1 w + y2 eta + y3 w eta with y_i in Z[1/3];
eta^2 = eta + 8, so mod 2 eta is 0 (prime P) or 1 (prime P').
This tool checks, on the exact point files: 2-integrality of every point, properness of both residue colourings on
every unit edge of the CLOSED gadget (open points + centre + 54 circle points), and the colours of (0,0) and (8/9,0).
Usage: python -I tools/f4_colouring.py
"""
import os, sys
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import monopair as M, pair_cegar as PC, orbit_law as OL, law_local as LL


def coords(p):
    """p = 8 integers (x and y numerators over DEN in the basis 1, sqrt3, sqrt11, sqrt33) -> (y0, y1, y2, y3)"""
    assert p[1] == 0 and p[2] == 0 and p[4] == 0 and p[7] == 0, "point is not in K"
    D = M.DEN
    x0, x1, x2, x3 = Fr(p[0], D), Fr(p[3], D), Fr(p[5], D), Fr(p[6], 3 * D)   # z = x0 + x1 a + x2 b + x3 ab
    return (x0 - x1 - x2 + x3, 2 * (x2 - x3), 2 * (x1 - x3), 4 * x3)


def residues(p):
    y = coords(p)
    assert all(t.denominator % 2 == 1 for t in y), f"not 2-integral: {y}"
    b = [t.numerator % 2 for t in y]                       # odd denominators are 1 mod 2
    r0 = b[0] + 2 * b[1]                                   # eta -> 0:  y0 + y1 w
    r1 = ((b[0] + b[2]) % 2) + 2 * ((b[1] + b[3]) % 2)     # eta -> 1: (y0 + y2) + (y1 + y3) w
    return r0, r1


def main():
    O, n, SP, nb, adj = LL.setup()
    RO = [residues(p) for p in O]; RS = {q: residues(q) for q in SP}
    for which, name in ((0, "P  (eta -> 0)"), (1, "P' (eta -> 1)")):
        bad = sum(1 for i in range(n) for j in adj[i] if j > i and RO[i][which] == RO[j][which])
        ne = sum(len(a) for a in adj) // 2
        badc = sum(1 for q in SP for i in nb[q] if RS[q][which] == RO[i][which])
        nce = sum(len(nb[q]) for q in SP)
        cc = [(a, b) for a in SP for b in SP if a < b and abs(abs((OL.EA[a] - OL.EA[b]) % 360 - 180) - 120) < 1e-6]
        badcc = sum(1 for a, b in cc if RS[a][which] == RS[b][which])
        cls = [sum(1 for r in RO if r[which] == c) for c in range(4)]
        print(f"prime {name}: monochromatic edges - open gadget {bad} of {ne}, circle-to-open {badc} of {nce}, "
              f"circle-to-circle {badcc} of {len(cc)}; colour classes of the open points {cls}")
        print(f"   colour of the centre: {RO[PC.Z0][which]}, of (8/9, 0): {RO[PC.Z1][which]}; "
              f"circle-point colours used: {sorted(set(RS[q][which] for q in SP))}")
    return RO, RS


if __name__ == "__main__":
    main()
