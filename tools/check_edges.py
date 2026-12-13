"""Exhaustive integer cross-check of the edge shortlist for the published disks."""
from math import isqrt
import numpy as np
import udg

GRID = 10**7
SCALE = 10**30
ROOTS = [isqrt(r * SCALE**2) for r in udg.RAD]


def _project(v):
    # Each scaled radical term contributes at most GRID times its coefficient in error before division.
    z = sum(a * b for a, b in zip(v, ROOTS)) * GRID
    divisor = SCALE * udg.DEN
    q = z // divisor
    if sum(map(abs, v)) * GRID >= divisor or abs(q) > 10**9:
        raise ValueError("point outside the supported integer grid")
    return q


def integer_edges(points):
    """Check all unordered pairs. Each projected coordinate errs by <2 grid units."""
    xy = [(_project(row[:8]), _project(row[8:])) for row in points.tolist()]
    if not xy:
        return []
    x, y = np.array(xy, dtype=np.int64).T.copy()
    # Squared grid distances are at most 8*10^18, below INT64_MAX.
    # Coordinate errors on differences are <4, hence norm error <6.
    pairs = []
    for i in range(len(x) - 1):
        d2 = (x[i + 1:] - x[i])**2 + (y[i + 1:] - y[i])**2
        near = np.flatnonzero((d2 >= (GRID - 6)**2) & (d2 <= (GRID + 6)**2))
        pairs.extend((i, i + 1 + j) for j in near.tolist())
    if not pairs:
        return []
    i, j = np.asarray(pairs).T
    # Shared field arithmetic, independent candidate generation.
    sq = udg.exact_sq_dist(points[i].astype(object) - points[j].astype(object))
    mask = (sq[:, 0] == udg.DEN**2) & (sq[:, 1:] == 0).all(axis=1)
    return [pairs[k] for k in np.flatnonzero(mask)]
