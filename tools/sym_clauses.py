"""
Transport open-gadget clauses through the 12 symmetries of open 4H4 (1 Dec 2026, idea 3 of the morning brainstorm).

Open 4H4 (pair_cegar.PC.O, 8 integers per point: x = (x1 + x3 sqrt3 + x11 sqrt11 + x33 sqrt33)/2592, y likewise) is
invariant under rotation by 60 degrees and under complex conjugation (H4 is), so a clause implied by the open-gadget
formula ("these points do not all carry these colours") stays implied after moving every point by one of the 12
symmetries (colours unchanged). This script checks EXACTLY that each symmetry maps O onto O and edges onto edges, then
appends the images of every clause in runs/mono/ring_cegar_W10_*/clauses.txt (its own output file excluded) to
runs/mono/ring_cegar_W10_sym/clauses.txt, which the ring_cegar*.py loops import (--share / --share-open).
Usage: python -I tools/sym_clauses.py
"""
import glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC


def m3(v):                                   # sqrt3 * (a + b sqrt3 + c sqrt11 + d sqrt33)
    a, b, c, d = v
    return (3 * b, a, 3 * d, c)


def rot60(p):
    x, y = p[:4], p[4:]
    nx = [u - w for u, w in zip(x, m3(y))]; ny = [u + w for u, w in zip(m3(x), y)]
    assert all(t % 2 == 0 for t in nx + ny), p
    return tuple(t // 2 for t in nx + ny)


def conj(p):
    return tuple(p[:4]) + tuple(-t for t in p[4:])


def main():
    O = PC.O; n = len(O); idx = {p: i for i, p in enumerate(O)}
    edges = {(min(i, j), max(i, j)) for i, j in PC.EDGES}
    maps = []
    for k in range(6):
        for refl in (False, True):
            def g(p, k=k, refl=refl):
                q = conj(p) if refl else p
                for _ in range(k): q = rot60(q)
                return q
            perm = [idx.get(g(p)) for p in O]
            assert None not in perm, f"rotation {60 * k}, reflection {refl}: a point leaves open 4H4"
            assert sorted(perm) == list(range(n))
            bad = sum(1 for i, j in edges if (min(perm[i], perm[j]), max(perm[i], perm[j])) not in edges)
            assert bad == 0, f"rotation {60 * k}, reflection {refl}: {bad} edges not preserved"
            maps.append(((k, refl), perm))
    print(f"12 symmetries checked exactly: each maps the {n} points and {len(edges)} edges of open 4H4 onto themselves")
    out_dir = os.path.join(ROOT, "runs", "mono", "ring_cegar_W10_sym"); os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "clauses.txt")
    have = set()
    if os.path.exists(out):
        for line in open(out):
            if ":" in line and line.endswith("\n"):
                have.add(tuple(sorted(int(t) for t in line.split(":", 1)[1].split())))
    src = set()
    for f in glob.glob(os.path.join(ROOT, "runs", "mono", "ring_cegar_W10_*", "clauses.txt")):
        if os.path.abspath(f) == os.path.abspath(out): continue
        for line in open(f):
            if ":" in line and line.endswith("\n"):
                c = tuple(sorted(int(t) for t in line.split(":", 1)[1].split()))
                if c and all(abs(l) <= 4 * n for l in c): src.add(c)
    new = 0
    with open(out, "a") as fo:
        for c in sorted(src):
            for (k, refl), perm in maps:
                if k == 0 and not refl: continue
                img = tuple(sorted((1 if l > 0 else -1) * (4 * perm[(abs(l) - 1) // 4] + (abs(l) - 1) % 4 + 1) for l in c))
                if img not in have and img not in src:
                    have.add(img); fo.write(f"sym: {' '.join(map(str, img))}\n"); new += 1
    print(f"{len(src)} open-gadget clauses -> {new} new symmetric images (file now {len(have)} clauses)")


if __name__ == "__main__":
    main()
