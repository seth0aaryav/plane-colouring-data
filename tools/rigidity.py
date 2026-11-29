"""
Can a 5-chromatic unit-distance graph be deformed (keeping every unit edge at length 1) to fit a smaller disk?

Rigidity matrix R: one row per edge (i, j), with p_i - p_j in the two columns of point i and p_j - p_i in those
of point j. Its nullspace is the space of infinitesimal motions that keep every edge length to first order.
Rotations and translations always give 3 dimensions. If the nullspace has dimension exactly 3, the framework is
infinitesimally rigid, hence rigid: no continuous deformation keeps all unit distances, so "deform to shrink the
radius" is impossible for the graph as a whole. Any extra dimension is a genuine first-order flex worth studying.

The smallest eigenvalues of R^T R are computed with a sparse shift-invert solver (floating point). This is
numerical evidence, not an exact proof: a clear gap between the 3 trivial zeros and the next eigenvalue is what
is reported. It also reports the points of degree 2 (each can rotate about the line through its two neighbours
if nothing else holds it) - with minimum degree 4 there are none.

Usage: python -I tools/rigidity.py OUT.md LABEL=POINTS.txt ...
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.sparse import coo_matrix, identity
from scipy.sparse.linalg import eigsh
import udg


def analyse(path, k=12):
    A = udg.load_points(path); F = udg.to_float(A); n = len(A)
    E = np.array(udg.unit_edges(A), dtype=np.int64)
    m = len(E)
    d = F[E[:, 0]] - F[E[:, 1]]
    rows = np.repeat(np.arange(m), 4)
    cols = np.stack([2 * E[:, 0], 2 * E[:, 0] + 1, 2 * E[:, 1], 2 * E[:, 1] + 1], axis=1).ravel()
    vals = np.stack([d[:, 0], d[:, 1], -d[:, 0], -d[:, 1]], axis=1).ravel()
    R = coo_matrix((vals, (rows, cols)), shape=(m, 2 * n)).tocsc()
    G = (R.T @ R).tocsc()
    t = time.time()
    w = eigsh(G + 1e-6 * identity(2 * n, format="csc"), k=k, sigma=0, which="LM", return_eigenvectors=False)
    w = np.sort(w) - 1e-6
    deg = np.bincount(E.ravel(), minlength=n)
    return n, m, w, time.time() - t, int((deg <= 2).sum())


def main():
    out = sys.argv[1]
    L = ["## Rigidity of the unit-distance frameworks (operator E: deformation)", "",
         "| Graph | Points | Edges | Constraints vs freedoms (edges / (2n-3)) | 12 smallest eigenvalues of R^T R | Trivial zeros | Extra flexes | Verdict |",
         "|---|---|---|---|---|---|---|---|"]
    for spec in sys.argv[2:]:
        label, path = spec.split("=", 1)
        n, m, w, sec, d2 = analyse(path)
        zeros = int((np.abs(w) < 1e-8).sum())
        gap = w[3] if len(w) > 3 else float("nan")
        flex = max(0, zeros - 3)
        verdict = ("infinitesimally rigid (numerically): no deformation keeps all unit edges" if zeros == 3 and gap > 1e-6
                   else f"{flex} first-order flex(es) beyond rotations/translations - worth studying" if flex else "unclear (small gap)")
        L.append(f"| {label} | {n:,} | {m:,} | {m / (2 * n - 3):.2f} | " + ", ".join(f"{x:.1e}" for x in w) +
                 f" | {min(zeros, 3)} | {flex} | {verdict} |")
        print(L[-1], f"({sec:.0f}s; degree-2 points: {d2})", flush=True)
    L += ["", "Reading: eigenvalues below 1e-8 count as zero. Exactly 3 zeros (2 translations + 1 rotation) followed by a clear gap means "
          "the whole framework is rigid, so the radius cannot be reduced by moving points continuously; only adding and removing points can.", ""]
    with open(out, "a") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
