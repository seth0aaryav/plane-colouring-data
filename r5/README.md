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
cannot be added leave no gap wider than 50.3 degrees around the circle. Another one, `hitting_all_ext_fc1_*` (found by
fixing the colours of the points farthest from the missing circle point and learning which of those patterns cannot
extend), breaks this: it takes 36 circle points in four runs of nine consecutive points (around 8°, 98°, 188° and 278°),
so its blocked points leave a gap of 69.6°. In particular the 7 circle points nearest 0° (the direction of (8/9, 0)) do
not force the pair, and neither do the 7 nearest 180°; cold CaDiCaL and Kissat had not found a colouring for either in
20 minutes. Six more (`hitting_all_ext_fcP9a1-3_*` and their mirror images `hitting_all_ext_fcMfcP9a1-3_*`, 36 circle
points each) show that the 9 consecutive circle points from 9.7° to 67.1°, from 26.4° to 76.8° and from 43.2° to 93.6°
(and the mirror images of these three arcs) do not force the pair either. For the maximal sets of circle points inside an arc of less than 180° - θ ≈ 111.5° (22 of them up to the
mirror), neither solver found a separating colouring in 20 minutes each for each of the 18 tried. If one of them forces the pair, two copies (the second rotated by
θ), moved slightly, give r5 < 1. These are time-outs, not proofs.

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

## Off-centre disks

**Lemma.** Let |v| > 1/2, let σ be the reflection in a line ℓ through the origin with |v − σ(v)| = 1, and let c lie on ℓ.
If a finite unit-distance graph X in the open disk D(c, R) contains (0,0) and v and forces them to share a colour, then
X ∪ σ(X) lies in D(c, R) (σ fixes c) and is not 4-colourable (v and σ(v) would both take the colour of the origin), so
r5 < R. The disk must contain the triangle (0,0), v, σ(v), of circumradius |v|²/√(4|v|² − 1) (at least 1/2, attained at
|v| = 1/√2): 0.5375 for v = (8/9, 0) and 0.5000 for y_A = (2/9)(√33 − 3, √11 − √3), |y_A| ≈ 0.7043.

**Certified forcing at radius 9/8.** `offcentre/q_t3-5_R9-8_4673_points.txt`: 4,673 points of 4H4 in the open disk
D(c, 9/8), c = (3/5)(cos φ, sin φ) with sin φ = 9/16 (the mirror line of the pair (0,0), (8/9,0)). Every proper
4-colouring gives (0,0) and (8/9,0) the same colour: Kissat 4.0.4 and CaDiCaL 1.9.5 both report UNSAT for the formula
"colour(0,0) ≠ colour(8/9,0)" (26,844 edges along the 54 unit vectors of H4, generated exactly), and interval arithmetic
at 60 digits certifies every point strictly inside the disk. Re-run (about 20 minutes):

    python -I r5/offcentre/verify_gadget_m.py r5/offcentre/q_t3-5_R9-8_4673_points.txt --m 4 --pair q --t 3/5 --R 9/8

(log: `offcentre/q_t3-5_R9-8_4673_verify.log`). So X ∪ σ(X), at most 9,345 points, is a unit-distance graph
in a disk of radius below 9/8 that is not 4-colourable.

**Radius 1 is out of reach of 4H4 for y_A.** `offcentre/4H4_yA_t9-20_R1_31069_points.txt` holds all 31,069 points of 4H4
in the open disk D(c_A, 1), c_A = (9/20)(cos φ_A, sin φ_A), φ_A = π/6 − arcsin(1/(2|y_A|)) ≈ −15.23° (the mirror line of
y_A). `offcentre/4H4_yA_t9-20_R1_31069_colouring.txt` is a 4-colouring that is proper on the complete unit-distance graph
(177,979 edges, edge set proved complete in exact arithmetic) and gives (0,0) colour 0 (line 13187 of the point file)
and y_A colour 1 (line 5595), so this point set does not force the pair:

    python -I tools/check_mono_colouring.py r5/offcentre/4H4_yA_t9-20_R1_31069_points.txt r5/offcentre/4H4_yA_t9-20_R1_31069_colouring.txt

(log: `offcentre/4H4_yA_t9-20_R1_31069_check.log`). Forcing at radius 1 with this centre therefore needs points outside
4H4; in 5H4 ∩ D(c_A, 1) (110,037 points) this colouring does not extend (1,468 new points see all four colours).

**Certified forcing at radius 11/10 with the denser 5H4.** `offcentre/5H4_yA_t9-20_R11-10_132455_points.txt`: all
132,455 points of 5H4 in the open disk D(c_A, 11/10) (same centre c_A as above). Every proper 4-colouring gives (0,0) and
y_A the same colour: CaDiCaL 1.9.5 (1,625 s) and Kissat 4.0.4 (3,302 s) both report UNSAT for the formula along the 54
unit vectors of H4 (1,193,412 edges), and interval arithmetic certifies every point strictly inside the disk (log:
`offcentre/5H4_yA_t9-20_R11-10_132455_verify.log`). With 4H4 alone in this disk (36,948 points) Kissat did not answer in
an hour. Re-run (hours):

    python -I r5/offcentre/verify_gadget_m.py r5/offcentre/5H4_yA_t9-20_R11-10_132455_points.txt --m 4 --pair yA --t 9/20 --R 11/10

So these points and their mirror images in the line through the origin at angle φ_A form a unit-distance graph in a
disk of radius below 11/10 that is not 4-colourable.

**Certified forcing at radius 109/100 (1.09).** `offcentre/5H4_yA_t9-20_R109-100_130130_points.txt`: 130,130 points (5H4: every sum of at most five of the 54 unit vectors of H4) in the open disk of
radius 109/100 about the centre on the mirror line (t = 9/20). Every proper 4-colouring gives (0,0) and y_A the same
colour: Kissat 4.0.4 (2,960 s) and CaDiCaL 1.9.5 (3,927 s) both report UNSAT for the formula along the unit vectors
of H4 (1,159,845 edges), drat-trim verifies the DRAT proof, and interval arithmetic certifies every point strictly inside
the disk (logs `offcentre/5H4_yA_t9-20_R109-100_130130_*.log`). With their mirror images these points form a unit-distance graph in a disk of
radius below 109/100 that is not 4-colourable. Re-run:

    python -I r5/offcentre/verify_gadget_m.py r5/offcentre/5H4_yA_t9-20_R109-100_130130_points.txt --m 4 --pair yA --t 9/20 --R 109/100 --drat

**Certified forcing at radius 217/200 (1.085).** `offcentre/5H4_yA_t9-20_R217-200_128972_points.txt`: 128,972 points (5H4: every sum of at most five of the 54 unit vectors of H4) in the open disk of
radius 217/200 about the centre on the mirror line (t = 9/20). Every proper 4-colouring gives (0,0) and y_A the same
colour: Kissat 4.0.4 (5,901 s) and CaDiCaL 1.9.5 (3,602 s) both report UNSAT for the formula along the unit vectors
of H4 (1,143,345 edges), drat-trim verifies the DRAT proof, and interval arithmetic certifies every point strictly inside
the disk (logs `offcentre/5H4_yA_t9-20_R217-200_128972_*.log`). With their mirror images these points form a unit-distance graph in a disk of
radius below 217/200 that is not 4-colourable. Re-run:

    python -I r5/offcentre/verify_gadget_m.py r5/offcentre/5H4_yA_t9-20_R217-200_128972_points.txt --m 4 --pair yA --t 9/20 --R 217/200 --drat

## Overlapping point sets in the open disk

The [overlap data and checker](overlap/README.md) give a 62,133-point test graph,
five certified 4-chromatic graphs and a minimum cover of 108 colouring families.

## Three rounds of component swaps on a reflected graph

The [122,011-vertex graph and six proof certificates](mirror/README.md) show
that three rounds of component swaps from the given 4-colouring of each
half cannot yield a proper 4-colouring of the union. Its chromatic number
is either four or five.

## Disk restrictions and a rotational extension

The [disk certificates and checker](disk-certificates/README.md) prove
four-colourability for every closed disk of radius 1.00922481 on the
8,450-point example. Three boundary vertices determine the exact first
failure of the first 172 maps. A further map covers the critical disk.
The 52,899-vertex extension and its 54,457-vertex rotational closure
both have chromatic number four. The extension has at least 17 Kempe
equivalence classes of four-colourings. The checker also certifies
eight four-chromatic graphs formed by reflecting subsets of the extension.

## Boundary colourings

[Three alternating sectors near the rim](boundary/README.md) cannot
each be monochromatic in a proper four-colouring of the open unit disk,
even within an arbitrarily thin outer band. The proof leaves the three
intervening sectors free. A separate exact checker verifies finite
precolouring obstructions on a forest and on integer grids.
