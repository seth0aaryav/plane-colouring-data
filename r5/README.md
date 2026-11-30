# Negative results for r5 < 1 through Parts' gadget

Notation (Parts): H is the 7-vertex wheel (the origin and the six unit vectors at multiples of 60 degrees),
Hm is the union of the copies of H rotated by j·arcsin(1/√12) for |j| ≤ m, and nHm is the n-fold Minkowski sum
Hm + ... + Hm (all sums, no trimming). 4H4 in the closed unit disk (31,639 points) forces (0,0) and (8/9,0) to
share a colour, and two copies rotated about the origin by θ = 2 arcsin(9/16) give r5 ≤ 1 (Polymath16).

**The forcing lives on the unit circle.** Strictly inside the unit circle the centre (0,0) of 4H4 has no neighbours at
all: its unit neighbours are exactly the 54 points of 4H4 on the circle, the spokes of H4 (the same holds for 5H4, 4H5
and 4H6, with 54, 66 and 78 circle points). So the open gadgets (`points/*_open.txt`) trivially do not force the pair;
they are the bases of the sets below. The question for r5 < 1 is which circle points can be kept.

Each set below comes with a 4-colouring that is proper on its **complete** unit-distance graph and gives (0,0) and
(8/9,0) different colours, so there the pair is **not forced**:

| Point set | Points | Unit-distance edges | Files |
|---|---|---|---|
| 4H4 in the lens D(c, 0.9999) ∩ D(c', 0.9999), c, c' = (1/16) e^(±iθ/2) (17 circle points) | 30,440 | 170,535 | `points/4H4_lens_t1_16_R09999.txt`, `colourings/4H4_lens_t1_16_R09999.txt` |
| 4H4 strictly inside the unit circle plus 36 of its 54 circle points | 31,621 | 183,852 | `points/4H4_open_plus36.txt`, `colourings/4H4_open_plus36.txt` |
| 5H4 strictly inside plus 36 of its 54 circle points | 111,733 | 892,200 | `points/5H4_open.txt` + `points/5H4_circle36.txt` |
| 4H5 strictly inside plus 44 of its 66 circle points | 87,519 | 479,602 | `points/4H5_open.txt` + `points/4H5_circle44.txt` |
| 4H6 strictly inside plus 52 of its 78 circle points | 195,113 | 1,008,750 | `points/4H6_open.txt` + `points/4H6_circle52.txt` |

For the last three rows append the circle file to the open file, and the matching colouring files likewise
(`colourings/*_open.txt` then `colourings/*_circle*.txt`). In the lens, two copies spun about the origin would fit in a
disk of radius 0.9999.

**Why the circle points matter for r5.** A set S of circle points that, added to the open gadget, forces the pair and
spans an arc shorter than 180° - θ ≈ 111.5° would give r5 < 1: copy 1 (open + S) and copy 2 rotated by θ have all their
circle points in one open half-plane, and moving the centre a little into that half-plane puts the 5-chromatic union
strictly inside a disk of radius < 1. Any S with at most two points is useless here (the centre then has at most two
neighbours, so it can always avoid the colour of (8/9,0)).

**No set of at most 3 circle points forces the pair.** `r5/circle/` holds 43 colourings of 4H4 strictly inside the
circle plus a set of circle points (`*_points.txt`: the added circle points, to append to `points/4H4_open.txt`;
`*_colouring.txt`: the colouring of all points in that order), each proper on the complete graph with the pair
separated. Every set of at most 3 circle points lies inside one of these sets, so none forces the pair (for at most 2
points this is trivial: the centre keeps a free colour). To recompute the bound from the colourings:

    python -I tools/hitting_bound.py OUTDIR r5/circle/*_colouring.txt --open r5/points/4H4_open.txt

It rebuilds, for each colouring, the largest set of circle points that can be added (exactly, hexagon by hexagon),
writes those extensions to OUTDIR to be checked with `tools/check_mono_colouring.py`, and prints the size of the
smallest set of circle points meeting every complement (here 4).

**An open question.** In the first 36 of these colourings (34 extensions plus `triples_T_*`), the circle points that
cannot be added leave no gap wider than 50.3 degrees around the circle. A later one, `hitting_all_ext_fc1_*` (found by
fixing the colours of the points farthest from the missing circle point and learning which of those patterns cannot
extend), breaks this: it takes 36 circle points in four runs of nine consecutive points (around 8°, 98°, 188° and 278°),
so its blocked points leave a gap of 69.6°. In particular the 7 circle points nearest 0° (the direction of (8/9, 0)) do
not force the pair, and neither do the 7 nearest 180°; cold CaDiCaL and Kissat had not found a colouring for either in
20 minutes. Six more (`hitting_all_ext_fcP9a1-3_*` and their mirror images `hitting_all_ext_fcMfcP9a1-3_*`, 36 circle
points each) show that the 9 consecutive circle points from 9.7° to 67.1°, from 26.4° to 76.8° and from 43.2° to 93.6°
(and the mirror images of these three arcs) do not force the pair either. For the maximal sets of circle points inside an arc of less than 180° - θ ≈ 111.5° (22 of them up to the
mirror), neither solver found a separating colouring in 20 minutes each for the 18 tried so far. If one of them forces the pair, two copies (the second rotated by
θ), moved slightly, give r5 < 1. Nothing is claimed here: a solver time-out is not a proof.

`colourings/*_open_centre_*.txt` are further colourings of the open gadgets (as noted above, the centre is isolated there).

## Checking

    python -I tools/check_mono_colouring.py r5/points/4H4_open_plus36.txt r5/colourings/4H4_open_plus36.txt --pair

    cat r5/points/4H6_open.txt r5/points/4H6_circle52.txt > p.txt
    cat r5/colourings/4H6_open.txt r5/colourings/4H6_circle52.txt > c.txt
    python -I tools/check_mono_colouring.py p.txt c.txt --pair

`tools/check_mono_colouring.py` needs no SAT solver and no formula. It reads the points (8 integers per line,
x = (x1 + x3√3 + x11√11 + x33√33)/den, the same for y; den is in the header) and finds every unit-distance pair from
scratch in exact integer arithmetic in Q(√3, √11). It then proves the edge set complete: a k-d tree counts, for every
point, the points at floating-point distance within 1e-6 of 1, and every pair in that annulus not already known is
decided exactly. Finally it checks each colouring on every edge. The 195,113-point set takes a few minutes.

The point sets can be rebuilt with `python -I tools/full_open_gadget.py n m OUT.txt` (all sums of n points of Hm, kept
iff |p| < 1 exactly; it uses `data/polymath_4h4/build.py`), which writes them in the same order.
`tools/circle_blocked.py` lists, for a colouring of an open gadget, which circle points cannot be added to it.

## Independent check of E. deNeve's G440 and G442

With his files (github.com/numbersandcode):

    python -I tools/verify_k21.py G440.k21 G440_points.txt --json graph440.json --edge G440.edge --cnf G440_k4.cnf

`tools/verify_k21.py` recomputes everything in exact arithmetic in Q(ζ21) (`tools/cyclo.py`): distinct points, the
.k21 and .json coordinates agree exactly, the unit-distance edges equal his edge list, his 5-colouring is proper, and
his G440_k4.cnf is exactly the 4-colouring formula of the recomputed graph plus three unit clauses fixing a triangle.
Both G440 (2,099 edges) and G442 (2,100 edges) pass, and so do the three 442-vertex graphs he derived from G449
(2,114, 2,135 and 2,156 edges).
