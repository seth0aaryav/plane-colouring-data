# Interval certificates for r5 < 0.945

Each script certifies, at the radius given on its command line, one of the numerical facts N1-N3 listed in
[../README.md](../README.md). The method is the same throughout. The parameter space is covered by boxes, every
inequality is evaluated in interval arithmetic with outward rounding (`mpmath.iv`, wrapped in `ivlib.py`), and a box
is split until the inequality holds on the whole box. A box is excluded only if every configuration in it violates
the domain conditions.

| Script | Certifies |
|---|---|
| `n1_crossing.py` | N1. The triangle orientation is fixed by rotation invariance; its centre ranges over [-0.62, 0.62]²; q = s(cos f, sin f), s in [r+, R], f in [0, 2π). |
| `n2_nested_pairs.py` | N2: nested rim pairs are less than 2.53° apart. Also gives the cluster widths used for families of nested points. |
| `n3_triangles.py` | N3 for triangles with a vertex in A_R. |
| `n3_rim_triples.py` | N3 for any three points with radii in [r+, R]: first angle 0 by rotation, the others ordered. |

`ivlib.py`, `common.py` and `fastm.py` are shared helpers. `output_R0.945.txt` is the output at R = 0.945; every
run reports `FAILED 0`.

    python -I n1_crossing.py 0.945
    python -I n2_nested_pairs.py 0.945
    python -I n3_triangles.py 0.945
    python -I n3_rim_triples.py 0.945

Each run takes a few seconds and needs numpy and mpmath (see `requirements-check.txt` at the repository root).
