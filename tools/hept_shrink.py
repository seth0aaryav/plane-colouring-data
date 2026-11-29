"""
shrink.py for points in Q(e^{i pi/21}) (12 integers / 49, tools/cyclo.py), e.g. the Heule-Przybocki P17 graph.

Only the edge computation differs from shrink.py: candidate pairs at float distance ~1 are kept only if the
difference is an exact unit vector (cyclo.is_unit). A missed edge could only make the formula easier, so an
UNSAT answer stays valid; every result is re-checked from its point file by tools/hept_certify.py.

Usage: python -I tools/hept_shrink.py POINTS.txt OUTDIR [--seed 0] [--solver cadical195]
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import cyclo as C
import udg
import shrink


def hept_unit_edges(A):
    A = [tuple(int(c) for c in row) for row in np.asarray(A).tolist()]
    F = C.to_float(np.array(A, dtype=np.int64)); n = len(A); E = []
    for i in range(n):
        d = np.hypot(*(F[i + 1:] - F[i]).T)
        for k in np.nonzero(np.abs(d - 1) < 1e-6)[0].tolist():
            j = i + 1 + k
            if C.is_unit(C.sub(A[i], A[j])):
                E.append((i, j))
    return E


def hept_load_points(path):
    A = np.loadtxt(path, dtype=np.int64, ndmin=2)
    assert A.ndim == 2 and A.shape[1] == 12, "expected 12 integers per line"
    return A


def hept_save_points(path, A):
    np.savetxt(path, np.asarray(A, dtype=np.int64), fmt="%d")


udg.unit_edges = hept_unit_edges
udg.load_points = hept_load_points
udg.save_points = hept_save_points

if __name__ == "__main__":
    shrink.main()
