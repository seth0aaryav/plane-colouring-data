# A different reflection with 84 unit bridges

Use the 61,006-point side from the [original mirror directory](../mirror/) and
reflect it around another line through its hub. The resulting graph
has 122,011 vertices, 704,102 edges and squared enclosing radius at
most 0.999997296626. Its chromatic number is four or five. The two
copies meet only at the hub and the 84 new cross edges are a matching.

**Verified restriction.** Starting from the arithmetic colouring of
one side, no sequence of up to two rounds of paired component swaps
can give a bridge endpoint a different colour from the hub. Thus if
one side of a hypothetical four-colouring is within two such rounds,
all 84 endpoints on the other side must differ from the hub. Without
any restriction on the sides, at least one side must have 42 or more
such differences. Each bridge requires at least one and the two hubs
are the same vertex.

## Placement and verification

Use coordinates from side.txt, each (a,b,c,d) representing
(a+b√33,c√3+d√11)/15552. Write the reflection as

    (x,y) ↦ (c x + s y, s x − c y)
    c = (1−t²)/(1+t²),  s = 2t/(1+t²).

Here c and s are real matrix entries. Choose a zero t of the polynomial
A+B t+C t² in geometry.json between the two integer numerators
there divided by the indicated scale. The coefficient basis is
1,√3,√11,√33. The two endpoint values have opposite signs, as certified
using square-root bounds from integer square roots. For an edge (i,j)
the polynomial results from clearing 1+t² in the squared unit-distance
condition between point i and reflected point j. Every claimed bridge
has proportional coefficients, checked exactly by multiplication in
this basis.

geometry.py checks the coordinates and the strict disk using interval
bounds. The grid scan checks every cross pair excluding the hub, whose
edges are included in the two original copies. Each coordinate has
error less than 20 divided by 10²⁰ before rounding to the nearest
10⁻⁸. The half-angle parameter interval has length 10⁻²⁰ and each
matrix entry has derivative at most two in magnitude. Rounding on
the coarser grid introduces less than one grid unit total error per
coordinate. The distance error is therefore less than three grid
units. Of 324 near pairs, the tight bounds exclude 240 and exact
arithmetic confirms 84. The input side edge list is authenticated
by hash and was separately checked by the original full geometry
audit this session. The full five-colouring is stored as raw unsigned
bytes in vertex order, left first, then reflected with its hub omitted.
A seven-vertex spindle on the left needs four colours.

## Proof of the swap restriction

A round pairs the four colours into two pairs, and swaps the two
colours on any selection of connected components within each pair.
Relabellings of all colours are free. Start with one of the three
pairings A that pair hub colour zero with k in {1,2,3}. The bit B
distinguishing the colours within each pair alternates on all edges
inside A. Each of 584 connected components independently chooses a
sign for B. Every terminal is in the hub component on the same side
of its bipartition. Thus B agrees with the hub on all terminals.

After this first round the colour is (A,B). A second round retaining
the same pairing combines with the first. Otherwise it retains B or
A XOR B, up to complementation. A XOR B is also an alternating bit
on edges internal to A, so both cases are covered as B varies. The
new colour is (B,C). Complement each bit globally to make it true at
the hub. For each edge four clauses exclude assignments on which
both bits agree across the edge. Require at least one terminal to
have false C. The resulting three contradictions prove the restriction.

Glucose 4 generated the three refutations. The verifier reconstructs
the signed component indices by union-find and uses MiniSat 2.2
to check each proof addition by reverse unit propagation, ending in
the empty clause. It also checks the spindle and all edges of the
five-colouring. Run from the repository root with NumPy and python-sat.

    python -I r5/mirror/audit.py
    python -I r5/mirror84/geometry.py
    python -I r5/mirror84/verify.py

The original mirror audit establishes the complete side edge list.
The second command verifies the additional cross edges for the new
reflection. The third checks the stored refutations and colour assignment.
The numerical angle only selects an initial interval. The sign change
and unit constraints are verified in exact arithmetic.
