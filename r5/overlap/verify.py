"""Replay the disk, edge, colouring and minimum-cover certificates using integer bounds."""
import json
import sys
from itertools import combinations
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import udg

DEN = 2592
BASE = 18833
POOL = 32479
GRID = 2**21
SCALE = 2**44
ROOTS = [isqrt(d * SCALE**2) for d in udg.RAD]


def enclose(row):
    """Return integer grid coordinates and a strict disk test at (-139,-53)/4000."""
    xy = []
    distance = 0
    den = DEN * SCALE
    for offset, centre in [(0, -139), (8, -53)]:
        low = high = 0
        for a, root in zip(row[offset:offset + 8], ROOTS):
            low += a * root + min(0, a)
            high += a * root + max(0, a)
        pos = ((low + high) * GRID + den) // (2 * den)
        assert (pos - 1) * den <= low * GRID <= high * GRID <= (pos + 1) * den
        xy.append(pos)
        distance += max(abs(4000 * low - den * centre), abs(4000 * high - den * centre))**2
    return xy, distance < (4000 * den)**2


def geometry(points):
    grid = []
    for row in points.tolist():
        xy, inside = enclose(row)
        assert inside
        grid.append(xy)
    x, y = np.asarray(grid, dtype=np.int64).T.copy()
    assert max(abs(x).max(), abs(y).max()) < 2**27
    assert all(abs(int(a)) < 100000 for row in points for a in row)
    # Each endpoint is within sqrt(2) grid units, hence an edge misses
    # the exact grid radius by less than 3. Test every shortlisted pair.
    pairs = []
    for i in range(len(points) - 1):
        sq = (x[i+1:] - x[i])**2 + (y[i+1:] - y[i])**2
        ids = np.flatnonzero((sq >= (GRID-3)**2) & (sq <= (GRID+3)**2))
        pairs.extend((i, i + 1 + int(j)) for j in ids)
    pairs = np.asarray(pairs)
    # Each output coefficient is a sum of at most 16 signed terms.
    assert 16 * max(udg.RAD) * 200000**2 < 2**63
    squared = udg.exact_sq_dist(points[pairs[:, 0]] - points[pairs[:, 1]])
    return pairs[(squared[:, 0] == DEN**2) & (squared[:, 1:] == 0).all(axis=1)]


def check_overlap(points, edges):
    open_points = np.loadtxt(HERE.parent / "points/4H4_open.txt", dtype=np.int64)
    spokes = np.loadtxt(ROOT / "data/polymath_4h4/H4.txt", dtype=np.int64)
    source = np.vstack((open_points, spokes))
    lifted = np.zeros((len(source), 16), dtype=np.int64)
    lifted[:, [0, 1, 4, 5, 8, 9, 12, 13]] = source
    gadget = {tuple(p) for p in lifted.tolist() if enclose(p)[1]}
    original = set(map(tuple, points[:POOL].tolist()))
    assert len(gadget) == 31032 and len(gadget & original) == 1378
    assert gadget - original == set(map(tuple, points[POOL:].tolist()))
    shared = np.array([tuple(p) in gadget for p in points[:POOL].tolist()])
    a, b = edges.T
    cross = a[(a < POOL) & (b >= POOL)]
    assert np.count_nonzero(~shared[cross]) == 725
    assert np.count_nonzero(b < POOL) == 185039


def check_colourings(edges, selection):
    pool_edges = edges[edges[:, 1] < POOL]
    a, b = pool_edges.T
    original = set(map(tuple, pool_edges[b < BASE].tolist()))
    assert len(original) == 98109
    # The tips of each diamond must match in three colours. The two
    # equalities identify adjacent endpoints, giving a contradiction.
    first, second = selection["diamonds"]
    assert first[1] == second[0] and tuple(sorted((first[0], second[1]))) in original
    for u, v, x, y in (first, second):
        assert len({u, v, x, y}) == 4
        for pair in [(u, x), (u, y), (v, x), (v, y), (x, y)]:
            assert tuple(sorted(pair)) in original

    colours = np.loadtxt(HERE / "subset.colours", dtype=int)
    assert colours.shape == (POOL,) and set(colours) <= {-1, 0, 1, 2, 3}
    keep = colours >= 0
    assert keep[:BASE].all() and keep.sum() == 32472
    mask = keep[a] & keep[b]
    assert mask.sum() == 184994 and (colours[a[mask]] != colours[b[mask]]).all()

    extra = selection["extra"]
    assert len(extra) == len(set(extra)) == 14 and all(BASE <= v < POOL for v in extra)
    extension = np.loadtxt(HERE / "extension.colours", dtype=int)
    assert extension.shape == (BASE + 14,) and set(extension) == set(range(4))
    colours = np.full(POOL, -1)
    colours[:BASE] = extension[:BASE]
    colours[extra] = extension[BASE:]
    mask = (colours[a] >= 0) & (colours[b] >= 0)
    assert mask.sum() == 98191 and (colours[a[mask]] != colours[b[mask]]).all()
    assert (a[mask] < BASE).all()


def check_expansion(base):
    extra = udg.load_points(HERE / "extra-32685.txt")
    points = np.vstack((base, extra))
    assert len(points) == len(set(map(tuple, points.tolist()))) == 32685
    edges = geometry(points)
    a, b = edges.T
    parent = np.loadtxt(HERE / "graph-31997.colours", dtype=int)
    current = np.loadtxt(HERE / "graph-32685.colours", dtype=int)
    assert parent.shape == (31997,) and current.shape == (32685,)
    assert set(parent) == set(current) == set(range(4))
    assert len(edges) == 184680 and (current[a] != current[b]).all()
    old = b < len(parent)
    assert old.sum() == 180663 and (parent[a[old]] != parent[b[old]]).all()

    # The added points are independent. Each sees all four old colours,
    # so even adding just one forces a change to the parent colouring.
    assert (a < len(parent)).all()
    seen = np.zeros((len(current) - len(parent), 4), dtype=bool)
    seen[b[~old] - len(parent), parent[a[~old]]] = True
    assert seen.all()
    print("Verified both four-colourings and all 688 individual obstructions.", flush=True)


def bits(array):
    return int.from_bytes(np.packbits(array, bitorder="little").tobytes(), "little")


def families(edges):
    a, b = edges[edges[:, 1] < BASE].T
    old, new = edges[(edges[:, 0] < BASE) & (edges[:, 1] >= BASE) & (edges[:, 1] < POOL)].T
    lines = (HERE / "seeds.txt").read_text().splitlines()
    assert len(lines) == 36
    table = np.zeros((POOL - BASE, 108), dtype=np.int64)
    uncut = {}
    total = 0
    for i, line in enumerate(lines):
        assert len(line) == BASE and set(line) == set("0123")
        cs = np.fromiter(map(int, line), dtype=int)
        assert (cs[a] != cs[b]).all()
        for j, partner in enumerate((1, 2, 3)):
            side = (cs == 0) | (cs == partner)
            same = side[a] == side[b]
            graph = csr_matrix((np.ones(same.sum()), (a[same], b[same])), shape=(BASE, BASE))
            count, component = connected_components(graph, directed=False)
            uncut[bits(side != side[0])] = bits(same)
            total += 1 << (count - 2)

            # Opposite colours in one component cannot be made equal by flips.
            keys = new * BASE + component[old]
            blocked = []
            for x, y in [(0, partner), sorted({1, 2, 3} - {partner})]:
                common = np.intersect1d(keys[cs[old] == x], keys[cs[old] == y])
                blocked.append(common // BASE)
            centres = np.intersect1d(*blocked)
            table[centres - BASE, 3*i + j] = 1

    assert len(uncut) == 108
    # Two compatible bipartitions specify a single four-colouring modulo
    # permutations. The third bipartition is their normalized XOR.
    overlaps = {tuple(sorted((p, q, p ^ q))) for p, q in combinations(uncut, 2)
                if uncut[p] & uncut[q] == 0}
    assert len(overlaps) == 36 and all(z in uncut for triple in overlaps for z in triple)
    total -= sum(sum(z in uncut for z in triple) - 1 for triple in overlaps)
    assert total > 2**2573
    print("Excluded colourings up to permutation:", total)
    return table


def check_minimum(table, chosen):
    assert table[np.asarray(chosen) - BASE].any(axis=0).all()
    assert table.any(axis=1).sum() == 7057
    proof = json.loads((HERE / "lower-14.json").read_text())
    assert proof["limit"] == 13
    masks = [sum(1 << int(i) for i in np.flatnonzero(row)) for row in table]
    visited = set()

    def visit(target, budget):
        assert budget >= 0 and target
        key = f"{target}-{budget}"
        if key in visited:
            return
        item = proof["nodes"][key]
        if "dual" in item:
            weights = np.zeros(108, dtype=np.int64)
            for i, w in item["dual"]:
                assert 0 <= i < 108 and (target >> i) & 1
                assert type(w) is int and 0 < w <= 10**8
                weights[i] = w
            assert int(weights.sum()) > budget * int((table @ weights).max())
        else:
            pivot = item["pivot"]
            assert budget > 0 and (target >> pivot) & 1
            branches = list(map(int, item["branches"]))
            assert all(0 < b <= target and b & target == b and (b >> pivot) & 1 for b in branches)
            # Every actual choice is dominated by one branch. Even if we
            # grant the whole branch for free after spending one point,
            # the remaining budget cannot cover the remaining families.
            for mask in masks:
                if (mask >> pivot) & 1:
                    assert any((mask & target) & ~b == 0 for b in branches)
            for branch in branches:
                visit(target ^ branch, budget - 1)
        visited.add(key)

    visit((1 << 108) - 1, 13)
    assert len(visited) == 603
    print("Minimum cover: 14 points. Checked 603 proof nodes.")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    points = udg.load_points(HERE / "points-2592.txt")
    assert len(points) == 62133
    edges = geometry(points)
    assert len(edges) == 356657
    check_overlap(points, edges)
    print("Verified 62,133 points strictly inside the disk and 356,657 unit edges.", flush=True)
    selection = json.loads((HERE / "selection.json").read_text())
    check_colourings(edges, selection)
    print("Verified chromatic number four on 18,833, 18,847 and 32,472 vertices.", flush=True)
    check_expansion(points[:BASE])
    check_minimum(families(edges), selection["extra"])


if __name__ == "__main__":
    main()
