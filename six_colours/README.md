# Six colours for graphs with few edges or few vertices

**Results.**
1. Every finite unit-distance graph with at most **785,124 edges** is 6-colourable (before: 666,773).
2. Every finite unit-distance graph with at most **25,353 vertices** is 6-colourable (before: 24,320).
3. For every d from **0.291116435** to 0.307 the plane has a 6-colouring in which five colours contain no two points at
   distance 1 and the sixth contains no two points at distance d (before: from 0.3018728).

The earlier values for 1 and 2 are from R. Chen, *Six-colourability of unit-distance graphs with at most 24,320 vertices or
666,773 edges*, Zenodo, 21 December 2026 (https://doi.org/10.5281/zenodo.25472115), and for 3 from Magic, *Six colors on
finite point sets*, Electric Math, 21 December 2026. The argument is
given below. Status: checked by the programs below, not peer reviewed. Result 2 also uses the published bound for the
crossing number of Buengener and Kaufmann (arXiv:2409.01733) and Buengener, Franz, Kaufmann and Pfister (arXiv:2505.24364).

![The two tilings](picture_tilings.png)

## Idea

Place the graph at random on a periodic tiling of the plane in six colours. With n vertices, m edges, blank share b and clash rate
p (the chance that a random unit segment has both ends in one colour), n b + m p < 1 gives a proper 6-colouring.

| file | tiles per period | sides | blank share b | clash rate p | gives |
|---|---|---|---|---|---|
| `edges_785124.six` | 12 | 29,900 | 0 | 1.2736834444100e-6 | m <= 785,124 |
| `edges_785104.six` | 12 | 29,900 | 0 | 1.2737160855704e-6 | m <= 785,104 |
| `vertices_25353.six` | 12 and 6 blank | 27,956 | 2.611146822e-5 | 2.5869018229167e-7 | n <= 25,353 |
| `vertices_25352.six` | 12 and 6 blank | 22,338 | 2.610930306e-5 | 2.5873907003195e-7 | n <= 25,352 |
| `edges_784218.six` | 12 | 4,820 | 0 | 1.2751545606612e-6 | m <= 784,218 |
| `vertices_25148.six` | 12 and 6 blank | 4,890 | 2.524714869e-5 | 2.8249131213101e-7 | n <= 25,148 |
| `forest_25607.six` | 12 and 6 blank | 32,232 | 2.693426114e-5 | 2.4374362868531e-7 | see below |

Format: `D` is the unit (coordinates are whole numbers divided by D), `U` and `W` are the periods, `N` the number of tiles; then one line
per tile with its colour (-1 is blank), its number of corners and the corners, counter-clockwise.

`forest_25607.six` is the tiling for the 25,607 vertices in the paper. They also use the forest on the blank vertices and the pairs of
circle centres of Magic's paper, so that count rests on Magic's paper; here only b and p of that tiling are checked.

## The argument

1. Random placement (Pritikin 1998, with the cost of the edges from O'Neill, Kirkby, Astra and Fable 2026). Rotate and translate the
   graph at random. The expected number of blank vertices and one-coloured edges together is n b + m p. If this is below 1, some
   placement has neither and no vertex on a border, so the colours of the tiles are a proper 6-colouring.
2. Border formula. Let P and Q be polygons with their borders run counter-clockwise. The measure of the pairs (x, angle) with x in P and
   x + e^(i angle) in Q is minus the sum, over the sides s of P and t of Q, of (direction of s . direction of t) times the double
   integral of g(y - x) over s and t, where g(z) = max(0, ln|z|). Reason: the Laplacian of g is the arc length on the unit circle, and
   the divergence theorem is used in x and in y. For disjoint interiors max(0, -ln|z|) gives the same value. Summed over all pairs
   of tiles of one colour and divided by 2 pi and the area of the cell this is p.
3. Number of edges (Magic 2026). If some unit-distance graph with at most 25,353 vertices is not 6-colourable, there is one with exactly
   25,353 vertices and fewer than 1,306,563 edges. This compares the crossings of the arcs between neighbours on the unit circles with
   the bound 6E - (266/9)(N - 2) for the crossing number; `edge_cap.py` does the count in exact arithmetic.

## Check it

Python 3.9 or later with `python-flint`, `mpmath` and `numpy`, and a C/C++ compiler. The outputs of our runs are in `output/`.

```
python tiling_exact.py edges_785124.six                      # exact: the tiles cover the plane once (2 s)
python tiling_exact_2.py edges_785124.six                    # the same, written separately (4 s)
clang++ -O2 -ffp-contract=off -std=c++17 -o clash_intervals clash_intervals.cpp
./clash_intervals edges_785124.six 2e-20 4                   # exact tiling test and interval bounds for p (half a minute)
for k in 0 1 2 3 4 5; do python clash_closed_form_parallel.py work edges_785124.six $k 6 cf$k.txt & done; wait
python clash_closed_form_parallel.py sum edges_785124.six cf0.txt cf1.txt cf2.txt cf3.txt cf4.txt cf5.txt
                                                             # closed form in ball arithmetic, both kernels (an hour on six cores)
python clash_closed_form_mpmath.py edges_785124.six 200      # closed form with another library (two hours)
python edge_cap.py                                           # the number of edges, and the sums for 25,148, 25,352 and 25,353 vertices
cc -O2 -o clash_direct clash_direct.c -lm
./clash_direct edges_785124.six det 64                       # direct computation without the border formula (40 minutes)
clang++ -O2 -std=c++17 -o random_segments random_segments.cpp
./random_segments edges_785124.six 40 4 7                    # random unit segments (40 s)
cd controls && python broken_copies.py ../edges_784218.six ../clash_intervals && python known_answers.py ../clash_intervals
```

Use `edges_785104.six` in the same way, and `vertices_25353.six`, `vertices_25352.six`, `forest_25607.six` and the earlier tilings with `1e-18` in `clash_intervals`; for the
earlier tilings `python clash_closed_form.py file.six 256 --both` takes about five minutes. `controls/` holds the tests that must fail
and the small tilings with known rates.

## The sixth colour (folder `range/`)

`family_0.29112_to_0.307.fam` holds 45 pieces and `family_0.291116435_to_0.29112.fam` 27 more; on each piece the corners are whole
numbers that move in a straight line with d.
`famcheck.py`, `exact_check.py` and `strip_check.py` are three separately written exact checks for all d at once, `famcontrols.py`
makes 52 damaged copies that have to be refused, `famrandom.py` throws random pairs. `check_published.py` checks the tilings of the
earlier papers in the same way. Run each with the family file as argument; for the second file `exact_check.py` also needs the
ends, `python exact_check.py family_0.291116435_to_0.29112.fam all 58223287/200000000 3639/12500`.

![The colourings at both ends](range/picture_range.png)

## The search (folder `search/`)

The programs that found the tilings; nothing in the proofs depends on them. `polish.cpp` moves all borders, `clean.py` with `map2six.py`,
or `gmap2six.py`, turns its output into `edges_784218.six` and `vertices_25148.six`, bit for bit. The newer tilings come from the
same search with more points on the borders. In `edges_785124.six` the corners and junctions of `edges_785104.six` were then moved, and in
`vertices_25353.six` the corners of the blank tiles were moved one at a time and the borders thinned out.

## Credit

The tilings start from Levy Ezra's pattern (*A periodic partial six-coloring of the plane and a bound for unit-distance graphs*, 2026,
https://github.com/levvy0g/hadwiger-nelson-17002, CC BY 4.0), regrouped by Erik deNeve and published with Magic's proof;
`search/ezra_pc6.csv` is that file, unchanged. The random placement is from D. Pritikin (1998), the cost of the edges from C. O'Neill,
M. Kirkby, Astra and Fable (2026), and the count of the edges from Magic (2026).
