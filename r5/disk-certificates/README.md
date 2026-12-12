# Disk restrictions and a rotational extension

These finite computations test ways of finding five-chromatic unit-distance
graphs in the open unit disk. Run the checker from the repository root
with NumPy and SciPy installed.

    python -I r5/disk-certificates/verify.py

All indices below start at zero. The checker reconstructs every unit edge.
It encloses each coordinate on a grid of spacing 10⁻⁸, scans all pairs
within a conservative error of three grid units from distance one and
tests the shortlisted squared distances exactly in the radical basis of
[udg.py](../../tools/udg.py). No SAT solver is needed to check the results.

## Every disk centre on the 8,450-point example

**Theorem.** Every closed disk of radius **1.00922481** cuts out a
four-colourable subgraph of the [8,450-point example](../../results/leanwalk_r1.05_8450_points.txt).
Deleting points from this fixed configuration cannot produce a
five-chromatic graph that fits in a disk of this radius or smaller.
Other point sets remain outside the scope of this result.

The proof uses 173 colour maps. There is a way to see exactly where
the first 172 stop working and why another map is useful.

### An exact threshold for the first 172 maps

Let P be the [8,450-point example](../../results/leanwalk_r1.05_8450_points.txt).
Let T be the triangle with vertices **765, 7565 and 1561** of P, and let
R be its circumradius. The numbering starts at zero. Rational interval
arithmetic gives

    1.00921996661 < R < 1.00921996662.

**Claim.** For every closed disk D of radius less than R, one of the
first 172 maps is a proper four-colouring of the unit-distance graph
on P ∩ D. This also holds for every open disk of radius R. For closed disks
of radius R there is exactly one exception for this family, the circumdisk
of T. Each of the 172 maps has a monochromatic unit edge in that disk.

The exceptional disk contains 7,780 points and 43,698 unit edges.
Map 173 gives a proper four-colouring on all of them. This separates
the failure of a particular family of maps from a chromatic obstruction.

### Why the triangle determines the threshold

Consider finitely many maps on a finite point set, each with at least
one conflict. Choose one monochromatic edge for each map. The smallest disk containing
all endpoints of the chosen edges makes every map fail. Conversely, any
closed disk where every map fails contains the endpoints of at least one
such choice. Thus the first failure radius is the minimum enclosing radius
over these finite choices. A smallest enclosing disk in the plane is
supported by a diameter or a triangle. This motivates a search for small
sets of boundary points.

Here the three support vertices suffice for a matching lower bound.
Write o for their circumcentre. The triangle is acute, so o is a strictly
positive weighted average of its three vertices, with weights summing
to one. For any disk centre z the same weighted average of the three
squared distances to z equals

    R² + |z − o|².

Consequently a closed disk of radius at most R containing all three
vertices must have centre o and radius R. An open disk of radius R
necessarily misses at least one of them.

### Certificate for all centres

The full graph has 51,128 unit edges. Each line of [maps.txt](maps.txt)
assigns one digit from 0 through 3 to every point of P in file order.
Map indices are zero-based, so map 173 has index 172.
The maps may have conflicts outside the disk in which they are used.

[boxes.txt](boxes.txt) lists 817 rectangles of possible disk centres,
one per row, in the format `x_min x_max y_min y_max i j k`. Divide the
first four integers by 100,000,000. The checker reconstructs a complete
subdivision by midpoint splits of the square [−4,4] × [−4,4], including
all box boundaries. A centre outside the square misses the point set
for these radii since all point coordinates have absolute value below 2.

* On 814 rectangles the last two entries are −1. Map i works on the
  whole rectangle.
* On the remaining three rectangles, use map i when vertex 765 is
  absent, map j when 7565 is absent, or map k when 1561 is absent.
  Any applicable choice works. The triangle argument guarantees a
  choice except at the stated closed circumdisk.

To check a map on a box B, discard edges incident to the vertex assumed
absent, if any. Enclose each coordinate of each endpoint p in a rational
interval. Let g(p,B) be the sum of the squared gaps between those
intervals and the corresponding coordinate ranges of B. Overlapping
intervals have gap zero. This bounds the squared distance from p to every
centre in B from below. For every remaining monochromatic unit edge uv,
the checker verifies

    max(g(u,B), g(v,B)) > (100921997 / 100000000)² > R².

At least one endpoint must therefore lie outside the disk. Finally the
checker encloses the circumcentre and radius using rational intervals,
classifies every point relative to this circle, and verifies that each
of the first 172 maps has a conflict on the closed circumdisk. The only points on its
boundary are the three specified vertices.

### Extending past the critical radius

A separate SAT search colours the closed circumdisk. The checker
verifies this new assignment on every induced edge. The last line of
maps.txt extends that assignment to P. With the extra map available,
[extended-boxes.txt](extended-boxes.txt) gives a second, independent
partition into 1,045 rectangles. Its first four columns have the same
meaning as in boxes.txt. Its fifth column gives one map for the whole
rectangle. The checker verifies the strict endpoint exclusion inequality
with radius 1.00922481 for every monochromatic edge, without omitting
any vertex. This proves the theorem including the disk boundary.

### How the maps were found

For each rectangle, score each map by its least squared exclusion bound
over all monochromatic edges. Split the rectangle with the weakest best
score and choose maps again on the children. To improve the maps near
a difficult centre, align the palettes of several promising maps on the
retained vertices. Start each vertex with a short list of suggested
colours. When a SAT solver reports a conflict, use the conflicting
restrictions to decide which lists to expand. Retain successful maps
and score the rectangles again. The final proof depends only on the
published coordinates, maps and box assignments.

## A four-chromatic extension and its rotational closure

[points.txt](points.txt) contains the larger graph in the repository's
16-integer coordinate format. The first two graphs are induced prefixes.
Every vertex lies at distance strictly below 199999/200000 from the origin.

| Prefix length | Unit edges | Chromatic number | Colouring |
| ---: | ---: | :---: | --- |
| 52,471 | 346,329 | 4 | [Seed](seed.colours) |
| 52,899 | 349,203 | 4 | [Extension](extension.colours) |
| 54,457 | 359,799 | 4 | [Closure](closure.colours) |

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
colouring. The checker verifies the partition.
The supplied [four-colouring](closure.colours) realizes `001122` on
the ring. Together with the seven-vertex lower bound this proves the
closure has chromatic number **four**.

### At least 17 Kempe classes on the 52,899-vertex graph

A Kempe change exchanges two colours on one connected component of
the subgraph they induce. The 17 proper four-colourings in
[kempe.txt](kempe.txt) are pairwise unreachable by any sequence of
such changes, even allowing arbitrary renaming of the four colours.

For each colouring the file gives two lines of 52,899 digits. The
first gives the colours in vertex order and the second marks a subset
with ones. The first six colourings restrict the closure colouring
after rotating the input vertices by 5, 4, 3, 2, 1 and 0 steps of 60
degrees, respectively. The seventh is [the extension](extension.colours).

**Proof.** Each marked subset contains all four colours. Within the
subset each pair of colours induces a connected graph. Thus every
vertex in the subset carrying either colour of a chosen pair belongs
to the same two-colour component of the full graph. A Kempe change
either exchanges the two labels throughout the subset or leaves it
unchanged. In either case all six connectivity properties persist.
By induction the partition of the subset into colour classes is
invariant under every sequence of changes.

For each of the 136 pairs of colourings, the checker finds more than
four distinct ordered pairs of labels on at least one of their two
marked subsets. On that subset a class of the reference colouring
splits into multiple classes in the other colouring. The invariant
therefore separates the two. This proves a lower bound on the number
of classes without assuming that the list is exhaustive.

### Eight four-chromatic reflected unions

Let S be the 15,926 vertices marked by the first line of
[reflections.txt](reflections.txt) and L the 21,987 vertices marked
for the seventh colouring in [kempe.txt](kempe.txt). Both use the
52,899-vertex ordering, and S is a subset of L. Given X equal to S
or L, take the union of its points with their images under the
reflection T(x,y) = (ux + vy, vx − uy).

| Reflection | u | v |
| ---: | --- | --- |
| 0 | 7/8 | −√15/8 |
| 1 | (−7 + 3√5)/16 | (7√3 + √15)/16 |
| 2 | 1/2 | √3/2 |
| 3 | 1/2 | −√3/2 |
| 4 | (−7 − 3√5)/16 | (−7√3 + √15)/16 |

The next eight lines of reflections.txt give one colouring each, in
the order below. Each digit corresponds to one distinct point of the
union in lexicographic order of its 16 integer coefficients.

| X | Reflection | Vertices | Unit edges |
| --- | ---: | ---: | ---: |
| S | 0 | 23,327 | 141,305 |
| S | 1 | 23,099 | 140,055 |
| S | 2 | 31,814 | 162,296 |
| S | 3 | 31,816 | 162,327 |
| S | 4 | 23,308 | 141,149 |
| L | 0 | 30,665 | 198,386 |
| L | 1 | 30,532 | 197,224 |
| L | 4 | 30,595 | 197,854 |

The checker reconstructs the unions, verifies the strict radius bound
199999/200000 and checks each colouring against every unit edge. In
each graph it also checks seven vertices against all possible assignments
of three colours. These conclusions apply to the listed finite graphs.
