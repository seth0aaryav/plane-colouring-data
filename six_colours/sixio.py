"""Reader for the .six format (whole numbers only); the format is described in README.md."""

import re

_INT = re.compile(r"^-?[0-9]+$")


def _i(tok):
    if not _INT.match(tok):
        raise ValueError("not a whole number: %r" % tok)
    return int(tok)


def load(path):
    with open(path) as fh:
        lines = [l.split() for l in fh.read().split("\n") if l.strip()]
    assert lines[0] == ["SIX1"], lines[0]
    assert lines[1][0] == "D" and len(lines[1]) == 2
    D = _i(lines[1][1])
    assert lines[2][0] == "U" and len(lines[2]) == 3
    U = (_i(lines[2][1]), _i(lines[2][2]))
    assert lines[3][0] == "W" and len(lines[3]) == 3
    W = (_i(lines[3][1]), _i(lines[3][2]))
    assert lines[4][0] == "PERM" and len(lines[4]) == 7
    perm = [_i(x) for x in lines[4][1:]]
    assert sorted(perm) == list(range(6))
    assert lines[5][0] == "N" and len(lines[5]) == 2
    N = _i(lines[5][1])
    assert len(lines) == 6 + N, (len(lines), N)
    polys = []
    for l in lines[6:]:
        col = _i(l[0])
        k = _i(l[1])
        c = [_i(x) for x in l[2:]]
        assert len(c) == 2 * k and k >= 3
        assert -1 <= col <= 5
        polys.append((col, [(c[2 * i], c[2 * i + 1]) for i in range(k)]))
    assert D > 0
    return D, U, W, perm, polys


def cross(ax, ay, bx, by):
    return ax * by - ay * bx


def area2(pts):
    """twice the signed area (exact integer)"""
    s = 0
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return s
