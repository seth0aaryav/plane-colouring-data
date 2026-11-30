"""
Arithmetic 4-colourings of Parts' gadget 4H4 (self-contained; needs r5/points/4H4_open.txt and data/polymath_4h4/H4.txt).

Closed gadget: the 31,585 points of 4H4 strictly inside the unit circle (the centre (0,0) included) and the 54 points
of H4 on the circle: 31,639 points. For each of the two primes P, P' above 2 in K = Q(sqrt(-3), sqrt(33)), the reduction z -> z mod P in F_4 (computed
exactly from the point coordinates) is checked to be a PROPER 4-colouring on every edge along the 54 unit vectors (the
complete unit-distance graph of these points has exactly these 54 edge directions: tools/check_mono_colouring.py finds
54 unit-vector types and proves the edge set complete). Both colourings give (0,0) and (8/9,0) the same colour,
as Parts' theorem says every 4-colouring must.
Usage: python -I structure/check_f4_colouring.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as CR

ROOT = os.path.dirname(HERE)


def main():
    S = CR.load_h4()
    O = [tuple(int(t) for t in l.split()) for l in open(os.path.join(ROOT, "r5", "points", "4H4_open.txt"))
         if l.strip() and not l.startswith("#")]
    assert (0,) * 8 in O                                     # the open gadget file includes the centre
    pts = O + S
    pos = {p: i for i, p in enumerate(pts)}
    assert len(pos) == len(pts) == 31585 + 54                 # 31,639 points of 4H4 in the closed unit disk
    R = [CR.residues(p) for p in pts]
    pair = (2304, 0, 0, 0, 0, 0, 0, 0)                     # (8/9, 0): x1 = 8/9 * 2592
    assert pair in pos
    for w, name in ((0, "P"), (1, "P'")):
        edges = bad = 0
        for p in pts:
            i = pos[p]
            for s in S:
                j = pos.get(tuple(a + b for a, b in zip(p, s)))
                if j is not None and j > i:
                    edges += 1
                    bad += R[i][w] == R[j][w]
        print(f"prime {name}: {edges} edges, monochromatic: {bad}; colour of (0,0): {R[pos[(0,) * 8]][w]}, "
              f"of (8/9,0): {R[pos[pair]][w]}")
        assert bad == 0
    print("RESULT: both residue colourings are proper 4-colourings of the closed gadget")


if __name__ == "__main__":
    main()
