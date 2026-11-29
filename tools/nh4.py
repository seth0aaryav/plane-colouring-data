"""
n-fold Minkowski sums nH4 of Parts' H4 (55 points: the 7-vertex wheel H rotated by j*arcsin(1/sqrt12), j=-4..4),
kept only inside a disk about the origin. Exact integer coordinates in the 4H4 format:
x = (x1 + x3 sqrt3 + x11 sqrt11 + x33 sqrt33)/2592, same for y.

A point of the final set inside |p| < R is a sum s_k + (n-k more terms of norm <= 1), so after k terms only
partial sums with |s_k| < R + (n - k) are kept (float test with a safety margin, which keeps a superset);
the final cut |p| < R (open) is exact.

Usage: python -I tools/nh4.py H4.txt n R OUT.txt
"""
import sys, time
from fractions import Fraction
import numpy as np
HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__)); sys.path.insert(0, HERE)
from monopair import sq_norm_num, inside, DEN

S3, S11, S33 = 3 ** 0.5, 11 ** 0.5, 33 ** 0.5


def fl(P):
    P = P.astype(np.float64)
    return np.stack([P[:, 0] + P[:, 1] * S3 + P[:, 2] * S11 + P[:, 3] * S33, P[:, 4] + P[:, 5] * S3 + P[:, 6] * S11 + P[:, 7] * S33], 1) / DEN


def main():
    h4f, n, R, out = sys.argv[1], int(sys.argv[2]), Fraction(sys.argv[3]), sys.argv[4]
    t0 = time.time()
    H = np.array([list(map(int, l.split())) for l in open(h4f) if l.strip() and not l.startswith("#")], dtype=np.int64)
    assert len(H) == 55 and all(sq_norm_num(h.tolist()) in ([0, 0, 0, 0], [DEN * DEN, 0, 0, 0]) for h in H), "H4 is not 55 points of norm 0 or 1"
    Rf = float(R)
    S = H.copy()
    for k in range(2, n + 1):
        lim = Rf + (n - k) + 1e-6
        parts = []
        for h in H:
            T = S + h
            F = fl(T)
            parts.append(T[np.hypot(F[:, 0], F[:, 1]) < lim])
        S = np.unique(np.concatenate(parts), axis=0)
        print(f"  after {k} terms: {len(S)} partial sums with |s| < {lim:.3f} ({time.time() - t0:.0f}s)", flush=True)
    F = fl(S); r = np.hypot(F[:, 0], F[:, 1])
    keep = [i for i in range(len(S)) if r[i] < Rf - 1e-9 or (r[i] < Rf + 1e-9 and inside(S[i].tolist(), R, False))]
    with open(out, "w") as f:
        f.write(f"# {n}H4 = H4 + ... + H4 ({n} terms), kept strictly inside |p| < {R}. {len(keep)} points.\n")
        f.write("# each line: x1 x3 x11 x33 y1 y3 y11 y33 ; x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592, same for y\n")
        f.write("".join(" ".join(map(str, S[i].tolist())) + "\n" for i in keep))
    print(f"{n}H4 strictly inside |p| < {R}: {len(keep)} points, max |p| = {r[keep].max():.6f} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
