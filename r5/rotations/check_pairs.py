#!/usr/bin/env python3
"""Check two centred copies of an open gadget for t = 2 cos(theta) in Q(sqrt(33))."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
from pathlib import Path


DEN = 3 * 2592
PERMUTATIONS = tuple(permutations(range(4)))
FULL = (1 << 24) - 1
FORBIDDEN = {
    (left, right): sum(1 << index for index, mapping in enumerate(PERMUTATIONS)
                       if mapping[right] == left)
    for left in range(4) for right in range(4)
}


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c + 33 * b * d, a * d + b * c


def scalar_product(first, second):
    # Coordinates are x + i*sqrt(3)*y, where x and y have integer coefficients
    # in 1, sqrt(33), with denominator DEN for each.
    xx = multiply(first[0], second[0])
    yy = multiply(first[1], second[1])
    return xx[0] + 3 * yy[0], xx[1] + 3 * yy[1]


def divide(num, den):
    a, b = den
    norm = a * a - 33 * b * b
    x, y = multiply(num, (a, -b))
    return Q(x, norm), Q(y, norm)


def positive(a, b):
    """Decide a + b sqrt(33) > 0 by rational operations."""
    if not b or (a >= 0 and b > 0) or (a <= 0 and b < 0):
        return a > 0 or (a >= 0 and b > 0)
    if b > 0:
        return 33 * b * b > a * a
    return a * a > 33 * b * b


def palette(x, y):
    # Expand x + (2w-1)y in the basis (1,w,eta,w*eta), using sqrt(33)=2eta-1.
    a, b = x
    c, d = y
    coeffs = [Q(q, DEN) for q in (a - b - c + d, 2 * (c - d), 2 * (b - d), 4 * d)]
    if any(q.denominator % 2 == 0 for q in coeffs):
        raise ValueError("A point has a non-integral coefficient at 2")
    a, b, c, d = [q.numerator % 2 for q in coeffs]
    # Encode a + b*w in F4 with the two bits a, b.
    return a + 2 * b, (a ^ c) + 2 * (b ^ d)


def read_lines(payload):
    lines = defaultdict(list)
    seen = set()
    for line in payload.splitlines():
        if not line.strip() or line.lstrip().startswith(b"#"):
            continue
        a, pad1, pad2, b, pad3, c, d, pad4 = map(int, line.split())
        point = (3 * a, 3 * b), (3 * c, d)
        if any((pad1, pad2, pad3, pad4)) or point in seen:
            raise ValueError("Expected distinct points in the published gadget format")
        seen.add(point)
        norm = scalar_product(point, point)
        if not positive(DEN**2 - norm[0], -norm[1]):
            raise ValueError("Expected every point strictly inside the unit disk")
        if norm == (0, 0):
            continue
        x, y = point
        slope = divide(y, x) if x != (0, 0) else None
        lines[slope].append((point, norm, palette(x, y)))
    return lines, len(seen)


def check(lines):
    pairs = 0
    masks = defaultdict(lambda: [0, 0, 0, 0])
    crossings = defaultdict(int)
    for group in lines.values():
        for left, right in combinations_with_replacement(group, 2):
            pairs += 1
            p, (a, b), p_colours = left
            q, (c, d), q_colours = right
            t = divide((a + c - DEN**2, b + d), scalar_product(p, q))
            if not (positive(2 + t[0], t[1]) and positive(2 - t[0], -t[1])):
                continue
            result = masks[t]
            for i, p_colour in enumerate(p_colours):
                for j, q_colour in enumerate(q_colours):
                    result[2 * i + j] |= FORBIDDEN[p_colour, q_colour]
                    if left is not right:
                        result[2 * i + j] |= FORBIDDEN[q_colours[i], p_colours[j]]
            crossings[t] += 1 if left is right else 2
    blocked = sorted(t for t, result in masks.items() if all(mask == FULL for mask in result))
    return pairs, masks, crossings, blocked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("points", type=Path)
    args = parser.parse_args()
    payload = args.points.read_bytes()
    lines, count = read_lines(payload)
    pairs, masks, crossings, blocked = check(lines)
    print(f"SHA-256 {sha256(payload).hexdigest()}")
    print(f"{count} open-disk points on {len(lines)} lines through the origin")
    print(f"{pairs} unordered pairs including repeated points")
    print(f"{len(masks)} parameters with a collinear cross-edge and |t| < 2")
    for reference in (Q(47, 64), Q(5, 4), Q(7, 8)):
        key = reference, Q(0)
        rejected = sum(mask.bit_count() for mask in masks.get(key, ()))
        print(f"t={reference}: {crossings.get(key, 0)} ordered crosses, {96 - rejected}/96 colourings survive")
    for a, b in blocked[:20]:
        print(f"No arithmetic choice survives collinear crosses at t={a} + ({b}) sqrt(33)")
    if blocked:
        raise SystemExit(f"{len(blocked)} parameters require further analysis")
    print("PASS: an arithmetic choice survives for every enumerated parameter")


if __name__ == "__main__":
    main()
