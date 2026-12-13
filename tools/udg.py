"""
Exact tools for unit-distance graphs with coordinates in Q(sqrt3, sqrt5, sqrt11).

File format (same as Shukla, arXiv:2611.06269): one point per line, 16 integers a_0..a_15,
    x = (sum_k a_k b_k) / 96,   y = (sum_k a_{8+k} b_k) / 96
with basis b = (1, sqrt3, sqrt5, sqrt15, sqrt11, sqrt33, sqrt55, sqrt165).

Everything that decides a mathematical fact here is done in exact integer arithmetic:
  * two points are joined iff their squared distance is EXACTLY 1;
  * a point is inside a disk iff rigorous rational bounds on its coordinates prove it.
Floating point is used only to shortlist candidate pairs (any pair within 1e-6 of
distance 1 is then decided exactly; float error here is below 1e-12).

This is an independent implementation, written without reusing Shukla's verify.py.
"""

from fractions import Fraction
from math import isqrt, prod

import numpy as np
from scipy.spatial import cKDTree

PRIMES = (3, 5, 11)
NB = 8
DEN = 96
# basis element m (a bitmask over PRIMES) is sqrt(RAD[m])
RAD = [prod(p for i, p in enumerate(PRIMES) if m >> i & 1) for m in range(NB)]
# b_m * b_n = COEF[m][n] * b_{m xor n}
COEF = [[prod(p for i, p in enumerate(PRIMES) if (m & n) >> i & 1) for n in range(NB)] for m in range(NB)]


def load_points(path):
    A = np.loadtxt(path, dtype=np.int64, ndmin=2)
    if A.ndim != 2 or A.shape[1] != 16:
        raise ValueError("expected 16 integers per line")
    if len({tuple(r) for r in A.tolist()}) != len(A):
        raise ValueError("repeated point")
    return A


def save_points(path, A):
    np.savetxt(path, A, fmt="%d")


def to_float(A):
    b = np.sqrt(np.array(RAD, dtype=float)) / DEN
    return np.stack([A[:, :NB] @ b, A[:, NB:] @ b], axis=1)


def exact_sq_dist(D):
    """D: [m, 16] integer differences. Returns [m, 8]: 96^2 * |d|^2 in the basis (exact)."""
    if not len(D):
        return np.zeros((0, NB), dtype=np.int64)
    # abs(INT64_MIN) overflows in int64. Compare the extrema separately.
    D = D.astype(object) if D.min() < -10**6 or D.max() > 10**6 else D.astype(np.int64)
    out = np.zeros((len(D), NB), dtype=D.dtype)
    for half in (0, NB):
        V = D[:, half:half + NB]
        for m in range(NB):
            for n in range(NB):
                out[:, m ^ n] += COEF[m][n] * V[:, m] * V[:, n]
    return out


def unit_edges(A):
    """All pairs (i < j) at distance exactly 1."""
    if len(A) < 2:
        return []
    if A.min() < -10**6 or A.max() > 10**6:
        # Large coefficients can lose the unit displacement when converted to float.
        # Subtract in Python integers first and avoid quadratic storage.
        obj = A.astype(object)
        edges = []
        for i in range(len(A) - 1):
            sq = exact_sq_dist(obj[i + 1:] - obj[i])
            keep = (sq[:, 0] == DEN**2) & (sq[:, 1:] == 0).all(axis=1)
            edges.extend((i, i + 1 + k) for k in np.flatnonzero(keep).tolist())
        return edges
    P = to_float(A)
    cand = cKDTree(P).query_pairs(1 + 1e-6, output_type="ndarray")
    dist = np.linalg.norm(P[cand[:, 0]] - P[cand[:, 1]], axis=1)
    cand = cand[dist > 1 - 1e-6]
    sq = exact_sq_dist(A[cand[:, 0]] - A[cand[:, 1]])
    unit = np.zeros(NB, dtype=sq.dtype)
    unit[0] = DEN * DEN
    keep = (sq == unit).all(axis=1)
    E = np.sort(cand[keep], axis=1)
    E = E[np.lexsort((E[:, 1], E[:, 0]))]
    return [tuple(e) for e in E.tolist()]


def _coord_bounds(vec, scale):
    """Rigorous rational interval for (sum vec_m sqrt(RAD_m)) / 96."""
    lo = hi = 0
    for m in range(NB):
        a = int(vec[m])
        if a == 0:
            continue
        s = isqrt(RAD[m] * scale * scale)       # s/scale <= sqrt(RAD) <= (s+1)/scale
        lo += a * s if a > 0 else a * (s + 1)
        hi += a * (s + 1) if a > 0 else a * s
    return Fraction(lo, scale * DEN), Fraction(hi, scale * DEN)


def max_sq_dist_from(A, cx, cy, scale=10 ** 30):
    """Rigorous upper bound on max |p - c|^2 over all points (exact rationals)."""
    cx, cy = Fraction(cx), Fraction(cy)
    worst = Fraction(0)
    for row in A.tolist():
        xl, xh = _coord_bounds(row[:NB], scale)
        yl, yh = _coord_bounds(row[NB:], scale)
        dx = max(abs(xl - cx), abs(xh - cx))
        dy = max(abs(yl - cy), abs(yh - cy))
        worst = max(worst, dx * dx + dy * dy)
    return worst


def inside_open_disk(A, cx, cy, r):
    return Fraction(r) > 0 and max_sq_dist_from(A, cx, cy) < Fraction(r) ** 2


def adjacency(n, E):
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    return adj


def best_triangle(adj, allowed=None):
    """A triangle with the largest total degree (used to break colour symmetry)."""
    best, best_score = None, -1
    verts = range(len(adj)) if allowed is None else allowed
    aset = None if allowed is None else set(allowed)
    for i in verts:
        ni = adj[i] if aset is None else adj[i] & aset
        for j in ni:
            if j <= i:
                continue
            for k in ni & adj[j]:
                if k <= j or (aset is not None and k not in aset):
                    continue
                score = len(adj[i]) + len(adj[j]) + len(adj[k])
                if score > best_score:
                    best, best_score = (i, j, k), score
    return best


def colouring_cnf(n, E, k=4, triangle=None):
    """Plain CNF: 'the graph has a proper k-colouring'. var(v, c) = v*k + c + 1."""
    var = lambda v, c: v * k + c + 1
    cl = [[var(v, c) for c in range(k)] for v in range(n)]
    for i, j in E:
        for c in range(k):
            cl.append([-var(i, c), -var(j, c)])
    if triangle is not None:
        for c, t in enumerate(triangle):
            cl.append([var(t, c)])
    return cl


def is_proper(col, E):
    return all(col[i] != col[j] for i, j in E)
