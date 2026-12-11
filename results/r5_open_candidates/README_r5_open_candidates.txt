Open candidates for a 5-chromatic unit-distance graph inside a disk of radius below 1 (11-12 December 2026)
==============================================================================================================

Question
--------
r5 is the infimum of the radii of disks that contain a 5-chromatic unit-distance graph. 0.86947 < r5 <= 1 is known; whether
r5 < 1 is open. A finite unit-distance graph that is NOT 4-colourable and lies strictly inside an open disk of radius 1
would show r5 < 1.

Construction (rotational closure)
---------------------------------
Pool: results/radius1_forcing/radius1_pool_points.txt (10,786 exact points strictly inside the open disk of radius 1 about
(-139/4000, -53/4000); 65,759 unit-distance pairs; 4-colourable). Its 74 unit directions are almost closed under the
rotation by 60 degrees (72 of the 74 are mapped onto the set), so for a pool point p, the pool points X' at distance < 0.99999
from p and their rotations about p by multiples of 60 degrees share many points and many unit-distance pairs, and all of
them stay inside the disk D(p, 0.99999). Rotating about a point that is not a pool point gives almost no shared structure.

Files (all exact; 16 integers per point in the format of tools/udg.py; each header gives the exact disk)
---------------------------------------------------------------------------------------------------------
r5_candidate_K6_1361_points.txt  33,463 points = 1 + 6 x 5,577 (6-fold symmetric about pool point 1361); 214,179 unit pairs
r5_candidate_K6_913_points.txt   34,399 points = 1 + 6 x 5,733 (6-fold symmetric about pool point 913); 221,763 unit pairs
r5_candidate_K2_1361_points.txt  15,771 points (pool part and one 60-degree copy, about pool point 1361); 95,918 unit pairs
r5_candidate_K2_913_points.txt   16,195 points (the same about pool point 913); 100,197 unit pairs
(Pool points 1361 and 913 are 0-based indices in radius1_pool_points.txt; the K2 sets are subsets of the K6 sets.)
Each set lies strictly inside the open disk of radius 199999/200000 = 0.999995 about the rational point given in its header
(checked in exact arithmetic). So if any of them is not 4-colourable, then r5 <= 0.999995 < 1.

Status
------
UPDATE 12 Dec 2026: K6_1361 and K2_1361 are 4-colourable (STATUS_UPDATE_2026-12-12.txt, checked colourings in this folder);
K6_913 and K2_913 remain undecided.
UNDECIDED when these files were published: SAT solvers (Kissat, CaDiCaL; for the 6-copy sets also with the symmetry breaking
of BreakID) were still running on all four. Two facts are known:
- Neither 6-copy set has a 4-colouring col with col(rho y) = sigma(col y) for all y, where rho is the 60-degree rotation
  and sigma a permutation of the 4 colours: sigma would satisfy sigma^6 = id, but both sets contain points at distance 1/sqrt3
  and 1/2 from the centre, whose images under rho^2 and rho^3 are at distance 1 from them, so sigma^2 and sigma^3 are not the
  identity; no permutation of 4 colours has order 6. (Not a verdict: a colouring may still exist.)
- A related tool for any coloured version: if a set X inside D(p, R), R < 1, contains p and every 4-colouring of X gives p
  and some q with 1/2 <= |pq| < 1 the same colour, then X together with its rotation about p by 2 arcsin(1/(2|pq|)) is not
  4-colourable (the rotation fixes p and the disk, and maps q to a point at distance 1 from q). The pool itself has no such
  pair near its centre (README_centre_screen.txt in results/radius1_forcing/).

Check
-----
python tools/certify.py results/r5_open_candidates/r5_candidate_K2_1361_points.txt <cx> <cy> 199999/200000 --solvers kissat404
(with the centre from the file's header) builds the exact graph, checks the disk and runs a solver. For the 33k-point sets
the exact unit pairs are best listed in chunks (the number of pairs within distance 1 is very large).
