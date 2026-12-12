"""Verify both disk certificates using integer arithmetic for all decisions."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import udg

if not __debug__:
    raise RuntimeError("Verification requires assertions enabled")

S = 10**8
N, M, L = 52471, 52899, 54457


def intervals(points):
    """Enclose each coordinate in units of 1/S, rounding outwards."""
    precision = 2**90
    roots = [isqrt(r * precision**2) for r in udg.RAD]

    def bounds(row):
        base = sum(a * b for a, b in zip(row, roots))
        lo = base + sum(min(0, a) for a in row)
        hi = base + sum(max(0, a) for a in row)
        den = 96 * precision
        return S * lo // den, -((-S * hi) // den)

    xy = np.array([[bounds(p[:8]), bounds(p[8:])] for p in points.tolist()],
                  dtype=np.int64)
    assert xy.min() > -2*S and xy.max() < 2*S
    assert np.all(xy[:, :, 1] - xy[:, :, 0] <= 2)
    return xy


def complete_edges(points, xy):
    """Scan all pairs on a grid, then decide the shortlist in the radical basis."""
    assert points.min() > -5000 and points.max() < 5000
    # Each midpoint has max coordinate error 1, so distance error is at most
    # 2 sqrt(2) in grid units. Squared distances are below 2 * (4*S)^2.
    x, y = (xy[:, :, 0] + 1).T.copy()
    pairs = []
    for i in range(len(x) - 1):
        r = (x[i+1:] - x[i])**2 + (y[i+1:] - y[i])**2
        js = i + 1 + np.flatnonzero((r >= (S-3)**2) & (r <= (S+3)**2))
        pairs.extend((i, j) for j in js.tolist())
    unit = [96**2] + [0]*7
    edges = []
    for start in range(0, len(pairs), 32000):
        block = np.array(pairs[start:start+32000])
        sq = udg.exact_sq_dist(points[block[:, 0]] - points[block[:, 1]])
        edges.append(block[(sq == unit).all(axis=1)])
    return np.concatenate(edges)


def verify_prices(seed, adj):
    cost = [[100000 if i < N and c != seed[i] else 0 for c in range(4)]
            for i in range(M)]
    lines = (HERE / "clique-weights.txt").read_text().splitlines()
    assert len(lines) == 10702
    total = 0
    for line in lines:
        row = list(map(int, line.split()))
        vertices, weights = row[:-4], row[-4:]
        assert 2 <= len(vertices) <= 3 and len(set(vertices)) == len(vertices)
        assert min(vertices) >= 0 and max(vertices) < M and min(weights) >= 0
        assert all(v in adj[u] for u, v in combinations(vertices, 2))
        total += sum(weights)
        for v in vertices:
            for c, weight in enumerate(weights):
                cost[v][c] += weight
    floor = sum(map(min, cost))
    assert (floor, total) == (1808872391, 1733767025)
    assert (floor - total + 99999) // 100000 == 752
    print("Verified lower bound of 752 changes to the seed.")


def rotation(points):
    x, y = points[:, :8], points[:, 8:]
    mul = np.array([3, 1]*4)
    xor = np.arange(8) ^ 1
    twice = np.column_stack([x - y[:, xor]*mul, y + x[:, xor]*mul])
    assert np.all(twice % 2 == 0)
    ids = {tuple(row): i for i, row in enumerate(points.tolist())}
    rot = np.array([ids[tuple(row)] for row in (twice // 2).tolist()])
    assert np.array_equal(np.sort(rot), np.arange(L)) and rot[:N].max() < N
    power = np.arange(L)
    union = set()
    for _ in range(6):
        union.update(power[:M].tolist())
        power = rot[power]
    assert len(union) == L and np.array_equal(power, np.arange(L))
    return rot


def verify_cases(rot, adj):
    ring = [15393, 26234, 37076, 37077, 26236, 15394]
    for i, v in enumerate(ring):
        assert rot[v] == ring[(i+1) % 6]
        assert {j for j, w in enumerate(ring) if w in adj[v]} == {(i+2)%6, (i-2)%6}
    legal = {p for p in product(range(4), repeat=6)
             if all(p[j] != p[(j+2) % 6] for j in range(6))}
    covered = set()
    for pattern in "001122 001123 001221 001223 001231 012012 012013".split():
        p = tuple(map(int, pattern))
        orbit = {tuple(f[p[(i+j) % 6]] for i in range(6))
                 for j in range(6) for f in permutations(range(4))}
        assert orbit.isdisjoint(covered)
        covered.update(orbit)
    assert len(legal) == 576 and covered == legal
    print("Verified seven disjoint cases covering all 576 ring assignments.")


def verify_swaps(seed, fixed, rot, edges, adj):
    u, v = edges[edges[:, 1] < N].T
    neighbours = [[j for j in adj[i] if j < N] for i in range(N, L)]

    def defects(col, count):
        return sum(len({col[j] for j in nb}) == 4 for nb in neighbours[:count])

    common = set(range(N, M))
    power = np.arange(N)
    for turn, expected in enumerate([428, 30, 125, 23, 125, 36]):
        col = seed[power]
        assert defects(col, M-N) == expected
        assert defects(fixed[power], L-N) == 348
        if turn == 3:
            assert np.count_nonzero(col != fixed[:N]) == 4806
        for k in (1, 2, 3):
            keep = (col[u] ^ col[v]) == k
            graph = csr_matrix((np.ones(keep.sum(), dtype=np.int8),
                                (u[keep], v[keep])), shape=(N, N))
            _, labels = connected_components(graph, directed=False)
            blocked = set()
            for i, nb in enumerate(neighbours[:M-N], start=N):
                forced = set()
                for a, b in combinations(nb, 2):
                    if labels[a] == labels[b] and col[a] != col[b]:
                        forced.update((col[a], col[b]))
                if len(forced) == 4:
                    blocked.add(i)
            assert blocked & {52476, 52479}
            common.intersection_update(blocked)
        power = rot[power]
    assert not common
    print("Verified the minimum of two individual blockers for 18 families.")


def verify_rotation():
    points = udg.load_points(HERE / "points.txt")
    assert points.shape == (L, 16)
    assert udg.inside_open_disk(points, 0, 0, Fraction(199999, 200000))
    edges = complete_edges(points, intervals(points))
    adj = udg.adjacency(L, edges.tolist())

    def check(name, n, k, count):
        col = np.loadtxt(HERE / (name + ".colours"), dtype=np.int64)
        assert col.shape == (n,) and set(col) == set(range(k))
        u, v = edges[edges[:, 1] < n].T
        assert len(u) == count and np.all(col[u] != col[v])
        print(f"Verified {n} vertices, {count} edges, {k} colours.", flush=True)
        return col

    seed = check("seed", N, 4, 346329)
    fixed = check("extension", M, 4, 349203)
    check("closure", L, 5, 359799)
    w = [15, 695, 154, 2385, 4438, 210, 1130]
    links = [(i, j) for i, j in combinations(range(7), 2) if w[j] in adj[w[i]]]
    assert all(any(c[i] == c[j] for i, j in links) for c in product(range(3), repeat=7))
    print("Verified the seven-vertex lower bound of four colours.")
    rot = rotation(points)
    verify_cases(rot, adj)
    verify_swaps(seed, fixed, rot, edges, adj)
    verify_prices(seed, adj)


def verify_cover():
    source = ROOT / "results/leanwalk_r1.05_8450_points.txt"
    digest = "faba07d450e449e6ea2de67adedd5bf7c4f35013f1188571c71a2f8265738c06"
    assert sha256(source.read_bytes()).hexdigest() == digest
    points = udg.load_points(source)
    assert points.shape == (8450, 16)
    xy = intervals(points)
    edges = complete_edges(points, xy)
    assert len(edges) == 51128
    rows = np.loadtxt(HERE / "boxes.txt", dtype=np.int64)
    assert rows.shape == (499, 5)
    leaves = {tuple(row[:4]) for row in rows.tolist()}
    assert len(leaves) == len(rows)
    todo = [(-4*S, 4*S, -4*S, 4*S)]
    splits = 0
    while todo:
        box = todo.pop()
        if box in leaves:
            leaves.remove(box)
            continue
        a, b, c, d = box
        splits += 1
        assert 3*splits < len(rows) and min(b-a, d-c) >= 2
        x, y = (a+b)//2, (c+d)//2
        todo.extend((i, j, k, l) for i, j in ((a, x), (x, b))
                    for k, l in ((c, y), (y, d)))
    assert not leaves

    maps = (HERE / "maps.txt").read_text().splitlines()
    assert len(maps) == 122 and set(rows[:, 4]) == set(range(len(maps)))
    conflicts = []
    for line in maps:
        assert len(line) == len(points) and set(line) <= set("0123")
        col = np.frombuffer(line.encode("ascii"), dtype=np.uint8)
        bad = edges[col[edges[:, 0]] == col[edges[:, 1]]]
        assert len(bad) > 0
        conflicts.append(xy[bad])

    minimum = None
    for a, b, c, d, i in rows.tolist():
        q = conflicts[i]
        lo, hi = np.array([a, c]), np.array([b, d])
        gap = np.maximum(0, np.maximum(q[:, :, :, 0] - hi, lo - q[:, :, :, 1]))
        bound = int((gap**2).sum(axis=2).max(axis=1).min())
        minimum = bound if minimum is None else min(minimum, bound)
    assert minimum == 10155281122026757 and minimum > 100773414**2
    print(f"Verified {len(rows)} boxes, {len(maps)} maps, {len(edges)} unit edges.")
    print(f"Minimum squared threshold {minimum}/{S**2}.")
    print("All closed disks of radius 1.00773414 pass on this point set.", flush=True)


if __name__ == "__main__":
    verify_cover()
    verify_rotation()
