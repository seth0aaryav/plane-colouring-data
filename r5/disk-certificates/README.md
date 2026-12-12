# Disk restrictions and a rotational extension

Two finite computations test ways of finding five-chromatic unit-distance
graphs in the open unit disk. Run the checker from the repository root
with NumPy and SciPy installed.

    python -I r5/disk-certificates/verify.py

All indices below start at zero. The checker reconstructs every unit edge.
It encloses each coordinate on a grid of spacing 10⁻⁸, scans all pairs
within a conservative error of three grid units from distance one and
tests the shortlisted squared distances exactly in the radical basis of
[udg.py](../../tools/udg.py). No SAT solver is needed to check the results.

## Every disk centre on the 8,450-point example

**Theorem.** Let P be the [8,450-point set](../../results/leanwalk_r1.05_8450_points.txt)
and D any closed disk of radius 1.00773414. The unit-distance graph
on P ∩ D admits a proper four-colouring.

In particular, deleting vertices from this example cannot produce a
five-chromatic graph that fits in a disk of this radius or smaller.
The theorem concerns subsets of this fixed configuration. It gives no
universal bound for other point sets.

### Proof

The full graph has 51,128 edges. Each line of [maps.txt](maps.txt)
assigns one digit from 0 through 3 to each point of P in file order.
A map can have monochromatic edges on P. It works throughout a box B
of disk centres if every such edge has at least one endpoint excluded
from every disk centred in B.

For a point p, enclose each coordinate in a rational interval. Let
g(p,B) be the sum of the squared gaps between these intervals and
the corresponding coordinate ranges of B. Overlapping intervals
have gap zero. Thus g(p,B) is a lower bound on the squared distance
from p to every centre in B. For each map f compute

    t(B,f) = min over monochromatic edges uv of max(g(u,B), g(v,B)).

A box is certified for closed disks of radius r whenever t(B,f) > r².
To build the cover, choose the map with the largest threshold on each
box. Split the box with the smallest current threshold into four children
and choose the maps again on those children. This concentrates work on
centres where the available colourings give the least margin.

[boxes.txt](boxes.txt) contains 499 rows of the form
`x_min x_max y_min y_max map_index`. Divide the four coordinates by
100,000,000. The checker reconstructs the subdivision of the whole square
[−4,4] × [−4,4] by integer midpoint splits, with both endpoints included
on each axis. A centre outside the square misses P since every coordinate
of P has absolute value below 2. Among all 499 boxes and their assigned
maps from the 122 lines of maps.txt, the smallest threshold is

    10155281122026757 / 10000000000000000 > (100773414 / 100000000)².

This strict inequality includes the disk boundary. Any subset inherits
the colouring by restriction.

## A four-chromatic extension and its rotational closure

[points.txt](points.txt) contains the larger graph in the repository's
16-integer coordinate format. The first two graphs are induced prefixes.
Every vertex lies at distance strictly below 199999/200000 from the origin.

| Prefix length | Unit edges | Chromatic number | Colouring |
| ---: | ---: | :---: | --- |
| 52,471 | 346,329 | 4 | [Seed](seed.colours) |
| 52,899 | 349,203 | 4 | [Extension](extension.colours) |
| 54,457 | 359,799 | 4 or 5 | [Closure](closure.colours) |

Each colouring lists one digit per vertex. The seven vertices
`15 695 154 2385 4438 210 1130` already require four colours.
The checker rules out all 2,187 assignments of three colours to them.

The 428 extra vertices each see all four colours on neighbours in the
seed. Let R rotate points by 60 degrees and let the rotated seed assign
vertex v the colour of R^j(v). For j from 0 to 5, the counts of extra
vertices seeing all four colours are 428, 30, 125, 23, 125 and 36.
Starting from the half-turn, releasing fixed colours near conflicts and
then releasing inconsistent sets of fixed colours produced the supplied
four-colouring. It changes 4,806 seed entries relative to the half-turn.

### Two vertices block 18 families of component swaps

For each rotated seed, split the colours into pairs by pairing c with
c XOR k for k in {1,2,3}. Retain edges within these pairs. One family
consists of all colourings obtained by independently swapping the two
colours on any selection of connected components, for this fixed pairing.

An extra vertex sees both colours of a pair under every swap choice
exactly when two of its neighbours of opposite colours belong to the
same component for that pair. Otherwise the swaps can align all its
neighbours in that pair on one colour. Apply this test to both pairs.
A vertex passing both tests individually prevents extension of every
colouring in the family.

For each of the 18 families, at least one of vertices 52476 and 52479
passes both tests. None of the 428 candidates passes for all families.
The minimum cover by this individual obstruction is therefore two.
The four-colouring of the extension shows why this restricted family
test does not settle four-colourability.

### At least 752 changes to the original seed

For each vertex and colour, charge 100,000 for changing the original
seed colour, zero otherwise. The 428 new vertices have zero initial cost.
Each row of [clique-weights.txt](clique-weights.txt) lists two or three
vertices forming a clique and then four nonnegative weights, one per
colour. Add each weight to the corresponding colour cost at each
vertex of the clique.

Any proper four-colouring uses a given colour at most once on each
clique. The total extra charge therefore cannot exceed the sum of the
weights. The sum of the minimum adjusted cost at each vertex is a lower
bound on the adjusted cost of any assignment. For d changed entries,

    100000 d + 1733767025 >= 1808872391,
    d >= 752.

The bound holds after any palette permutation since relabelling gives
another proper colouring. The comparison here is with the original
seed on the first 52,471 vertices.

### Seven cases for the closure

Taking the union of all six rotations of the extension adds 1,558
vertices. The restriction of the extension colouring to the seed,
in each of its six orientations, leaves 348 vertices of the closure
seeing all four colours among their seed neighbours.

The ring `15393 26234 37076 37077 26236 15394` in rotation order
induces two interlaced unit triangles. Their 24 × 24 labelled colourings
split into seven disjoint classes under rotation and palette permutation.

    001122  001123  001221  001223  001231  012012  012013

Checking one representative per class suffices because rotation is a
graph automorphism. This reduction imposes no symmetry on a full
colouring. The checker verifies the partition. The existence of a
four-colouring of the closure remains undecided here.
