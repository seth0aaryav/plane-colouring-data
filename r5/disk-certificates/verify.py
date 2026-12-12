"""Verify the disk and colouring certificates using integer arithmetic for all decisions."""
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


def digits(line, size, alphabet="0123"):
    assert len(line) == size and set(line) <= set(alphabet)
    return np.frombuffer(line.encode("ascii"), dtype=np.uint8) - ord("0")


def verify_classes(edges, adj, closure, fixed, rot):
    """Each marked set retains its colour partition under every Kempe change."""
    rows = (HERE / "kempe.txt").read_text().splitlines()
    assert len(rows) == 34
    cols = [digits(row, M) for row in rows[::2]]
    masks = [digits(row, M, "01").astype(bool) for row in rows[1::2]]
    u, v = edges[edges[:, 1] < M].T
    for col, mask in zip(cols, masks):
        assert np.all(col[u] != col[v]) and set(col[mask]) == set(range(4))
        for a, b in combinations(range(4), 2):
            unseen = set(np.flatnonzero(mask & ((col == a) | (col == b))).tolist())
            stack = [unseen.pop()]
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if y in unseen:
                        unseen.remove(y)
                        stack.append(y)
            assert not unseen

    # All four reference colours occur. Five or more ordered pairs of
    # labels imply that one reference colour has split into two or more.
    def split(i, j):
        t = masks[i]
        return len(np.unique(4*cols[i][t] + cols[j][t])) > 4

    assert all(split(i, j) or split(j, i) for i, j in combinations(range(17), 2))
    for i in reversed(range(6)):
        assert np.array_equal(cols[i], closure[:M])
        closure = closure[rot]
    assert np.array_equal(cols[6], fixed)
    print("Verified 17 distinct Kempe classes on the 52,899-point graph.", flush=True)
    return masks[6]


# In the coordinate basis, columns after the denominator give u and v
# for the reflection (x, y) -> (u*x + v*y, v*x - u*y).
REFLECTIONS = [
    (8,  [7, 0, 0, 0],   [0, 0, 0, -1]),
    (16, [-7, 0, 3, 0],  [0, 7, 0, 1]),
    (2,  [1, 0, 0, 0],   [0, 1, 0, 0]),
    (2,  [1, 0, 0, 0],   [0, -1, 0, 0]),
    (16, [-7, 0, -3, 0], [0, -7, 0, 1]),
]


def reflected_union(p, axis):
    def multiplication(coefficients):
        z = coefficients + [0]*4
        return np.array([[z[i ^ j]*udg.COEF[i ^ j][j] for j in range(8)]
                         for i in range(8)], dtype=np.int64)

    den, u, v = REFLECTIONS[axis]
    a, b = multiplication(u), multiplication(v)
    matrix = np.block([[a, b], [b, -a]])
    assert np.array_equal(matrix @ matrix, np.eye(16, dtype=np.int64)*den**2)
    raw = p @ matrix.T
    assert np.all(raw % den == 0)
    return np.unique(np.vstack((p, raw // den)), axis=0)


def verify_reflections(points, large):
    rows = (HERE / "reflections.txt").read_text().splitlines()
    assert len(rows) == 9
    small = digits(rows[0], M, "01").astype(bool)
    assert small.sum() == 15926 and large.sum() == 21987 and np.all(~small | large)
    # Mask, reflection, vertex and edge counts, and a seven-point obstruction.
    cases = [
        (small, 0, 23327, 141305, [70, 13, 16, 1, 724, 236, 250]),
        (small, 1, 23099, 140055, [93, 15, 19, 2, 801, 292, 309]),
        (small, 2, 31814, 162296, [104, 107, 436, 444, 8, 7, 108]),
        (small, 3, 31816, 162327, [147, 574, 580, 1633, 0, 19, 20]),
        (small, 4, 23308, 141149, [103, 405, 409, 1228, 0, 11, 12]),
        (large, 0, 30665, 198386, [228, 56, 66, 5, 1426, 598, 631]),
        (large, 1, 30532, 197224, [230, 56, 67, 7, 1431, 597, 629]),
        (large, 4, 30595, 197854, [192, 46, 55, 4, 1295, 527, 558]),
    ]
    for row, (mask, axis, size, count, w) in zip(rows[1:], cases):
        p = reflected_union(points[:M][mask], axis)
        assert len(p) == size and udg.inside_open_disk(p, 0, 0, Fraction(199999, 200000))
        edges = complete_edges(p, intervals(p))
        col = digits(row, size)
        assert len(edges) == count and np.all(col[edges[:, 0]] != col[edges[:, 1]])
        adj = udg.adjacency(size, edges.tolist())
        links = [(i, j) for i, j in combinations(range(7), 2) if w[j] in adj[w[i]]]
        assert all(any(z[i] == z[j] for i, j in links) for z in product(range(3), repeat=7))
        print(f"Reflection {axis}, {size} vertices, {count} edges, chromatic number 4.",
              flush=True)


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
    closure = check("closure", L, 4, 359799)
    assert closure[[15393, 26234, 37076, 37077, 26236, 15394]].tolist() == [0, 0, 1, 1, 2, 2]
    w = [15, 695, 154, 2385, 4438, 210, 1130]
    links = [(i, j) for i, j in combinations(range(7), 2) if w[j] in adj[w[i]]]
    assert all(any(c[i] == c[j] for i, j in links) for c in product(range(3), repeat=7))
    print("Verified the seven-vertex lower bound of four colours.")
    rot = rotation(points)
    verify_cases(rot, adj)
    verify_swaps(seed, fixed, rot, edges, adj)
    verify_prices(seed, adj)
    large = verify_classes(edges, adj, closure, fixed, rot)
    verify_reflections(points, large)


SUPPORT = (765, 7565, 1561)


def critical_disk(points, xy):
    """Enclose the acute triangle's circumcentre and classify every point."""
    def add(a, b):
        return a[0] + b[0], a[1] + b[1]

    def sub(a, b):
        return a[0] - b[1], a[1] - b[0]

    def mul(a, b):
        terms = [x*y for x in a for y in b]
        return min(terms), max(terms)

    def divide(a, b):
        assert b[0] > 0
        return mul(a, (1 / b[1], 1 / b[0]))

    def dot(u, v):
        return add(mul(u[0], v[0]), mul(u[1], v[1]))

    def coords(p):
        return [udg._coord_bounds(p[i:i+8], 10**40) for i in (0, 8)]

    a, b, c = (coords(points[i]) for i in SUPPORT)
    u = [sub(b[j], a[j]) for j in range(2)]
    v = [sub(c[j], a[j]) for j in range(2)]
    uu, uv, vv = dot(u, u), dot(u, v), dot(v, v)
    # The three angles are acute. The circumcentre is strictly interior.
    assert uv[0] > 0 and uv[1] < min(uu[0], vv[0])
    det = sub(mul(uu, vv), mul(uv, uv))
    alpha = divide(mul(vv, sub(uu, uv)), add(det, det))
    beta = divide(mul(uu, sub(vv, uv)), add(det, det))
    assert alpha[0] > 0 and beta[0] > 0 and alpha[1] + beta[1] < 1
    offset = [add(mul(alpha, u[j]), mul(beta, v[j])) for j in range(2)]
    centre = [add(a[j], offset[j]) for j in range(2)]
    r2 = dot(offset, offset)
    assert Fraction(100921996661, 10**11)**2 < r2[0]
    assert r2[1] < Fraction(100921996662, 10**11)**2

    lo = np.array([(s*S)//1 for s, t in centre], dtype=np.int64)
    hi = np.array([-((-t*S)//1) for s, t in centre], dtype=np.int64)
    assert lo.min() > -S and hi.max() < S
    lower = np.maximum(0, np.maximum(xy[:, :, 0] - hi, lo - xy[:, :, 1]))
    upper = np.maximum(hi - xy[:, :, 0], xy[:, :, 1] - lo)
    inside = (upper**2).sum(axis=1) < 100921996**2
    outside = (lower**2).sum(axis=1) > 100921997**2
    assert set(np.flatnonzero(~(inside | outside))) == set(SUPPORT)
    inside[list(SUPPORT)] = True
    assert inside.sum() == 7780
    return inside


def verify_partition(rows):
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
    assert rows.shape == (817, 7)
    verify_partition(rows)
    maps = (HERE / "maps.txt").read_text().splitlines()
    assert len(maps) == 173 and set(rows[:, 4:].ravel()) == {-1, *range(172)}
    inside = critical_disk(points, xy)
    assert inside[edges].all(axis=1).sum() == 43698
    conflicts = []
    for index, line in enumerate(maps):
        assert len(line) == len(points) and set(line) <= set("0123")
        col = np.frombuffer(line.encode("ascii"), dtype=np.uint8)
        bad = edges[col[edges[:, 0]] == col[edges[:, 1]]]
        # Only the last map works on the closed circumdisk.
        assert bool(inside[bad].all(axis=1).any()) == (index < 172)
        conflicts.append(bad)

    def check(box, i, omitted=None, radius=100921997):
        assert 0 <= i < len(maps)
        bad = conflicts[i]
        if omitted is not None:
            bad = bad[(bad != omitted).all(axis=1)]
        q = xy[bad]
        a, b, c, d = box
        lo, hi = np.array([a, c]), np.array([b, d])
        gap = np.maximum(0, np.maximum(q[:, :, :, 0] - hi, lo - q[:, :, :, 1]))
        assert np.all((gap**2).sum(axis=2).max(axis=1) > radius**2)

    special = 0
    for row in rows.tolist():
        box = row[:4]
        if row[5:] == [-1, -1]:
            check(box, row[4])
        else:
            special += 1
            for i, omitted in zip(row[4:], SUPPORT):
                check(box, i, omitted)
    assert special == 3
    extended = np.loadtxt(HERE / "extended-boxes.txt", dtype=np.int64)
    assert extended.shape == (1045, 5)
    verify_partition(extended)
    for row in extended.tolist():
        check(row[:4], row[4], radius=100922481)
    print("Verified the unique first failure for the first 172 maps.")
    print("Map 173 covers the 7,780 vertices of the critical disk.")
    print("Every closed disk of radius 1.00922481 passes on this point set.", flush=True)


if __name__ == "__main__":
    verify_cover()
    verify_rotation()
