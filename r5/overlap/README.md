# Four-colourings and a minimum cover in the open unit disk

Fourteen extra points block 108 specified families of four-colourings
of an 18,833-vertex graph. This is the minimum within a pool of 13,646
candidates under the individual blocking rule below. The enlarged graph
still has a four-colouring, supplied here.

| Graph | Vertices | Unit edges | Chromatic number |
| --- | ---: | ---: | --- |
| Base | 18,833 | 98,109 | 4 |
| Base with the 14 blockers | 18,847 | 98,191 | 4 |
| Expansion before adding 688 points | 31,997 | 180,663 | 4 |
| Coloured subset of the pool | 32,472 | 184,994 | 4 |
| Expansion with all 688 points | 32,685 | 184,680 | 4 |
| Pool combined with a portion of 4H4 | 62,133 | 356,657 | Undetermined |

All points lie strictly inside the open unit disk centred at
$(-139/4000,-53/4000)$. The combined graph is a test case for the
five-colour question. The results here leave the bound on $r_5$ open.

## Reproduce the checks

With the repository dependencies installed, run the following from the root.

    python3 -I r5/overlap/verify.py

The checker uses integer bounds on the coordinates to find potential unit
edges. It tests squared lengths exactly in the radical basis, checks the
colourings and a seven-vertex Moser spindle, rebuilds the full incidence
table and checks the 603 reachable nodes of the lower-bound certificate.
The proof needs no SAT solver.

## Extending the base graph to 32,685 vertices

A separate expansion of the same 18,833-vertex base graph gives a
31,997-vertex graph with [a four-colouring](graph-31997.colours).
Each of the next 688 points has neighbours of all four colours in that
assignment. Adding even one of them forces a change to the old colouring.
The 688 points are mutually nonadjacent. A [different four-colouring](graph-32685.colours)
works for the entire expanded graph, including all 688 points. The base
graph contains the spindle, so both graphs require exactly four colours.

To reconstruct the expansion, append [extra-32685.txt](extra-32685.txt)
to the first 18,833 rows of [points-2592.txt](points-2592.txt). Both use
denominator 2592. Take the first 31,997 rows for the smaller graph.
Both colouring files follow this vertex order. The minimum-cover result
below uses the original candidate pool.

## What the 14 points block

Each row of [seeds.txt](seeds.txt) gives a proper colouring of the base
graph. Each of the three ways to split its four colours into two pairs
partitions the vertices into two bipartite induced subgraphs. A family
consists of all colourings that respect this partition, up to renaming
colours. In each connected component on either side we can independently
exchange its two colours. The 36 rows give 108 distinct partitions.

A candidate blocks a family if **that point alone** cannot be added to
any colouring in the family. On each side it must have neighbours of
both colours in a single connected component. Such neighbours are the
endpoints of an odd-length path and stay differently coloured under
every allowed exchange. Conversely, if one side lacks such a component,
its components can be flipped to leave a colour free for the candidate.

The checker finds 7,057 candidates blocking at least one family. The
14 selected candidates are mutually nonadjacent and cover all families.
The minimum concerns individual blockers. Several points might also
obstruct an extension through interactions among their constraints.

### Why 13 points cannot cover these families

Each node in [lower-14.json](lower-14.json) has a set of remaining families
and a budget. At a leaf, nonnegative integer weights give a total greater
than the budget times the greatest weight covered by any single point.
At a branch, every cover must include a point blocking the chosen family.
The checker verifies that the coverage of every such choice is contained
in a listed branch. Removing that entire branch and spending one point
gives an easier subproblem. The proof rules out every such subproblem,
starting with budget 13.

### Counting the excluded colourings

The spindle forces all four colours to occur. With $k$ components
across both sides, a family has $2^{k-2}$ colourings up to renaming,
since exchanging the two colours on either whole side is a global
renaming. Two different partitions are compatible precisely when every
edge crosses at least one of them. In that case their common refinement
gives one colouring up to renaming. Its third partition is the exclusive
or of the first two when vertex zero is put on side zero.

There are 36 triple overlaps and no overlaps of multiplicity two.
Subtracting 72 from the sum of the family counts gives more than
$2^{2573}$ excluded colourings. The checker prints the exact integer.

## Data layout

[points-2592.txt](points-2592.txt) uses zero-based row indices. Each
coordinate has eight coefficients in the basis
$(1,\sqrt3,\sqrt5,\sqrt{15},\sqrt{11},\sqrt{33},\sqrt{55},\sqrt{165})$,
with **denominator 2592** for both coordinates. The first eight entries
encode the horizontal coordinate.

- Rows 0 through 18,832 give the base graph. The next 13,646 rows are
  candidate points. Together they form the 32,479-point pool.
- [selection.json](selection.json) lists the 14 selected row indices.
  [extension.colours](extension.colours) gives the base colours followed
  by colours for these indices in order. Each diamond lists the two tips
  and then the two hubs. In three colours its tips must agree. The two
  diamonds would force the endpoints of an edge to agree.
- [subset.colours](subset.colours) has one entry per pool point. The value
  -1 excludes that vertex from the certified subset.
- The remaining rows complete the union with 31,032 retained points from
  [open 4H4](../points/4H4_open.txt) and the eligible unit spokes from
  [H4](../../data/polymath_4h4/H4.txt). The constructions share 1,378
  vertices. There are 725 edges between their exclusive parts.
