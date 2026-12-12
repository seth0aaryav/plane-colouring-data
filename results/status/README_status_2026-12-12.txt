Research status, 12 December 2026
=================================

Certified (two independent SAT solvers on the exact graph, drat-trim on a DRAT proof, exact geometry)
---------------------------------------------------------------------------------------------------
- Table 1 (README.md) lists 5-chromatic unit-distance graphs with the fewest known vertices in open disks of given radii.
  New on 11 December: 7,533 vertices in an open disk of radius 1.065 (results/leanwalk_r1.065_7533_points.txt; the 31,171-
  vertex Polymath16 graph was the smallest known at that radius). Rows at radius 1.06, 1.055 and 1.05 (7,829, 8,102 and
  8,450 vertices) had passed drat-trim and were finishing their second certificates; each row is added here when certified.

Negative results with checkable data (results/radius1_forcing/)
-------------------------------------------------------------
- A 10,786-point pool strictly inside the open unit disk forces none of 12 candidate pairs (12 separating 4-colourings), and
  nothing near its centre (18 colourings and every Kempe swap). So the reflection and rotation constructions cannot be
  applied to the pool as it is.

Open
----
- r5 < 1: four exact candidate sets strictly inside a disk of radius 0.999995 (results/r5_open_candidates/), undecided
  when published.
  Update: all four are 4-colourable (checked colourings in that folder, STATUS_UPDATE_2026-12-12.txt), so none shows r5 < 1.
- Radius 1.035 and 1.04: the refutation runs on the corresponding sets were stopped on 12 Dec 2026 without a verdict;
  both stay undecided.
