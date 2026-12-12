Radius-1 forcing data (11 December 2026)
========================================

Point pool
----------
radius1_pool_points.txt: 10,786 points, all strictly inside the open disk of radius 1 about (-139/4000, -53/4000) (checked in
exact arithmetic; the largest distance from that centre is 0.999985055). Exact coordinates, 16 integers a_1..a_16 per point:
x = (a_1 + a_2 s3 + a_3 s5 + a_4 s15 + a_5 s11 + a_6 s33 + a_7 s55 + a_8 s165) / 96, and y the same with a_9..a_16, where sK is
the square root of K (the format of tools/udg.py). The exact unit-distance graph on the pool has 65,759 edges. It is
4-colourable: every radius1_separating_*.txt file below is a proper 4-colouring of it.

Question
--------
Reflection lemma: if a point set X forces two of its points p, q (they get the same colour in every proper 4-colouring of X),
1/2 < |pq| = d < 1, and X lies in a disk D(c, r) whose centre c is on the line L through p at angle arcsin(1/(2d)) to pq, then X
together with its mirror image in L is not 4-colourable (the mirror fixes p and sends q to q' with |qq'| = 2d sin(arcsin(1/(2d)))
= 1, so q and q' would need the same colour) and it still lies in D(c, r). If r < 1, this gives a 5-chromatic unit-distance
graph inside an open disk of radius below 1.

Result (negative)
-----------------
radius1_lead_pairs.txt lists 12 pairs (p, q) of the pool (0-based indices) with 1/2 < |pq| < 1 that were candidates for such a
forced pair (equal in every 4-colouring of the pool known when they were chosen, and with a mirror line that keeps the pool
inside a disk of radius below 1; the best such radius was 0.99995). None of them is forced:
radius1_separating_<p>_<q>.txt is a proper 4-colouring of the pool (one colour 0-3 per point, in the order of
radius1_pool_points.txt; checked on all 65,759 exact unit edges) in which p and q get different colours. So the reflection
construction does not apply to these pairs of this pool.

The two-copy idea is J. Parts' construction of a 5-chromatic unit-distance graph in a disk of radius 1 (Polymath16,
seventeenth thread, comments 27111-27155, 10-13 February 2021:
https://dustingmixon.wordpress.com/2021/02/01/polymath16-seventeenth-thread-declaring-victory/#comment-27111).

Check
-----
With tools/udg.py: load the pool (udg.load_points), list its exact unit edges (udg.unit_edges), and test that each colouring
gives different colours to the two ends of every edge and to p and q. All 12 pass.
