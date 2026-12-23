"""Reader for the piece file.  Everything stays an exact Python int.
A 'moving point' is a 4-tuple (x1,y1,x2,y2): position at s=0 is (x1,y1)/N and at s=1 (x2,y2)/N."""

import collections

Piece = collections.namedtuple("Piece", "idx N d1 d2 U V tiles")  # tiles: list of (colour, [moving points])


def read(path):
    tok = open(path).read().split()
    vals = [int(t) for t in tok]  # raises on anything that is not an integer
    pos = 0
    out = []
    while pos < len(vals):
        N, d1, d2, ux, uy, vx, vy, n = vals[pos : pos + 8]
        pos += 8
        tiles = []
        for _ in range(n):
            c, m = vals[pos], vals[pos + 1]
            pos += 2
            assert 1 <= c <= 6 and m >= 3
            co = []
            for _ in range(m):
                q = tuple(vals[pos : pos + 4])
                pos += 4
                assert len(q) == 4
                co.append(q)
            tiles.append((c, co))
        out.append(Piece(len(out), N, d1, d2, (ux, uy), (vx, vy), tiles))
    assert pos == len(vals)
    return out
