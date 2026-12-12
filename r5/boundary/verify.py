"""Verify the finite precolouring obstructions with integer and rational arithmetic."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import gzip
import json

if not __debug__:
    raise RuntimeError("Enable assertions for certificate verification")

HERE = Path(__file__).resolve().parent
# (scale, radial cutoff in thousandths, prescribed sector bits) maps to
# (number of contradictions, distinct prescribed points, checked unit links).
EXPECTED = {
    (425, 820, 42): (2, 7413, 12812),
    (325, 780, 56): (1, 3801, 6331),
    (425, 820, 63): (67, 178562, 422413),
    (425, 900, 63): (8, 74616, 145331),
    (1105, 978, 63): (1, 63303, 165688),
}


def sector(p):
    """Index of the open 60-degree sector centred on a multiple of 60 degrees."""
    x, y = p
    assert x != 0 and x*x != 3*y*y
    if x*x > 3*y*y:
        return 0 if x > 0 else 3
    if y > 0:
        return 1 if x > 0 else 2
    return 4 if x < 0 else 5


def squared(p, q=(0, 0)):
    return (p[0]-q[0])**2 + (p[1]-q[1])**2


def verify_grids():
    pins = defaultdict(set)
    counts = defaultdict(int)
    links = defaultdict(int)
    with gzip.open(HERE / 'grids.jsonl.gz', 'rt', encoding='ascii') as stream:
        for line in stream:
            n, cutoff, mask, roots, rows = json.loads(line)
            key = n, cutoff, mask
            assert key in EXPECTED and n % 2 == 1
            counts[key] += 1
            seen = set()
            colours = []
            for i, row in enumerate(rows):
                assert all(type(z) is int for z in row)
                x, y, *parents = row
                p = x, y
                assert p not in seen and squared(p) < n*n
                seen.add(p)
                if not parents:
                    k = sector(p)
                    assert mask & (1 << k)
                    assert squared(p) * 1000**2 > (cutoff*n)**2
                    assert p not in pins[key]
                    pins[key].add(p)
                    colours.append(k % 3)
                    continue
                available = set(range(4))
                for j in parents:
                    assert 0 <= j < i and colours[j] in available
                    assert squared(p, rows[j]) == n*n
                    links[key] += 1
                    available.remove(colours[j])
                assert len(available) <= 1
                if not available:
                    assert roots == [i]
                colours.append(next(iter(available), None))

            assert all(type(j) is int and 0 <= j < len(rows) for j in roots)
            if len(roots) == 1:
                assert colours[roots[0]] is None
            else:
                u, v = roots
                assert squared(rows[u], rows[v]) == n*n
                assert colours[u] == colours[v] and colours[u] is not None
                links[key] += 1

    for key, expected in EXPECTED.items():
        assert (counts[key], len(pins[key]), links[key]) == expected
        print(f"Grid {key} verified. Disjoint contradictions = {counts[key]}.")


def multiply(p, q):
    a, b = p
    x, y = q
    return a*x - b*y, a*y + b*x


def verify_forest():
    data = json.loads((HERE / 'forest.json').read_text())
    tree, turns = ([tuple(map(Fraction, p)) for p in data[name]]
                   for name in ('points', 'rotations'))
    assert len(tree) == 14 and len(turns) == 8 and turns[0] == (1, 0)
    for x, y in turns:
        assert x*x + y*y == 1 and x > 0 and y >= 0 and y*y < 3*x*x

    # All gaps modulo 60 degrees are below 2 atan(1/15).
    for (a, b), (x, y) in zip(turns, turns[1:]):
        assert a*y > b*x and 113*(a*x + b*y) > 112
    x, y = turns[-1]
    low = Fraction(17320508, 10**7)
    assert low**2 < 3 and 113*(x + low*y) > 224

    pins = {}
    for i, p in enumerate(tree):
        if i % 7 < 2:
            assert squared(p) < Fraction(1, 3)
        else:
            assert squared(p) > Fraction(163, 250)**2
            # Positive rescaling leaves the sector unchanged.
            left, right = (sector(multiply(p, (15, sign))) for sign in (-1, 1))
            assert left == right
            pins[i] = left % 3

    edges = {(0, 7)}
    for h in (0, 7):
        for i, j in [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (1, 6)]:
            edges.add((h+i, h+j))
    points = [multiply(turn, p) for turn in turns for p in tree]
    assert len(set(points)) == 112 and max(map(squared, points)) < Fraction(9, 10)**2
    actual = {(i, j) for i, j in combinations(range(112), 2)
              if squared(points[i], points[j]) == 1}
    assert actual == {(14*k+i, 14*k+j) for k in range(8) for i, j in edges}
    for assignment in product(range(4), repeat=4):
        col = {**pins, **dict(zip([0, 1, 7, 8], assignment))}
        assert any(col[i] == col[j] for i, j in edges)
    print("Verified the 112-point forest for every sector rotation.")


if __name__ == '__main__':
    verify_forest()
    verify_grids()
