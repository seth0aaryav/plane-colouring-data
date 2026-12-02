# The arithmetic structure of Parts' gadget

Notation as in `r5/README.md`: H4 is the origin and the 54 unit vectors of `data/polymath_4h4/H4.txt` (the wheel H rotated
by j·arcsin(1/√12), |j| ≤ 4), and nH4 is the n-fold Minkowski sum. All points lie in the field K = Q(√−3, √33), and
M, the Z-span of the 54 unit vectors, is a lattice of rank 4. The prime 2 splits in K into two primes P, P′, each
with residue field F₄.

## 1. Arithmetic 4-colourings (exact)

For either prime, reducing a point modulo it, z ↦ z mod P ∈ F₄, is additive and non-zero on every unit vector of H4.
It is therefore a proper 4-colouring of the unit-distance graph of the whole lattice M (edges along the 54 unit
vectors).

On Parts' closed gadget (the 31,639 points of 4H4 in the closed unit disk) both colourings are proper on all 184,194
edges, and both give (0,0) and (8/9,0) the same colour:

    python -I structure/check_f4_colouring.py

## 2. Flip colourings

For c ∈ F₄∖{0}, let L_c be the span of the unit vectors whose residue is c; it has index 8 in M. A **flip colouring**
is z ↦ s(z mod P + c·f(z mod L_c)), for a permutation s of the colours and an arbitrary function f from the 8 cosets
to {0, 1}.

Flip colourings are proper. An edge inside a coset keeps its colour difference, which is the residue of its unit
vector and so non-zero. An edge between cosets has a residue different from c, so its colour difference (residue + c)
is non-zero.

## 3. Theorem: local rigidity of the lattice (computer-assisted)

**In every proper 4-colouring of 3H4 (all sums of three elements of H4; 23,083 points, 167,808 edges along the 54
unit vectors), the colouring of H4 (the origin and its 54 neighbours) is a flip colouring.**

Consequently, every 4-colouring of the infinite unit-distance graph on M is a flip colouring around every point.
Radius 2 is not enough: 2H4 has 4-colourings that are not flip colourings around the origin.

How it is verified:
- `check_ring_rigidity.py` builds the formula from `data/polymath_4h4/H4.txt` alone. It first checks its inputs
  exactly: every unit vector has norm 1 and a non-zero residue modulo both primes, and each L_c has index 8.
- The formula says "3H4 is properly 4-coloured, colour(0) = 0, and H4 is coloured by none of the 264 flip colourings
  with colour(0) = 0". CaDiCaL 1.9.5 and Kissat 4.0.4 both report it unsatisfiable, in about 40 s each.
- The same formula (`B3_rigidity.cnf.gz`, as written with `--cnf`) has a DRAT proof checked by drat-trim
  (`B3_rigidity_drat.txt`: `s VERIFIED`).
- Any unit-distance pairs beyond the 54 directions could only remove colourings, so the statement also holds for the
  complete unit-distance graph.

Commands:

    python -I structure/check_ring_rigidity.py
    python -I structure/check_ring_rigidity.py --cnf B3.cnf      # then: python -I tools/drat_check.py B3.cnf

## 4. What this explains (computational observations, not theorems)

Parts' gadget lives in the unit disk, which contains no copy of 3H4, so the theorem does not apply to it directly.
Even so, the colourings of the open gadget that separate (0,0) from (8/9,0) behave like flip colourings:

- In 209 such colourings found by SAT search, about 98.8% of the points follow a flip colouring. The remaining
  points are low-degree points near the disk's edge, and no ring point is among them.
- The two primes P and P′ match the two cases of the rotation law observed in those colourings.
- The flip colourings, a finite family (2 primes × 3 values of c × 2⁸ patterns), refute exactly the arcs of
  consecutive circle points that are known not to force the pair:

| Consecutive circle points | 6 | 7 | 8 | 9 | ≥ 10 |
|---|---|---|---|---|---|
| Arcs refuted by a flip colouring (of 54) | 54 | 54 | 48 | 24 | 0 |

Each refutation is an explicit colouring. One of them is published here. Append `flip_arc_9.7_67.1_circle_points.txt`
(the 9 circle points from 9.7° to 67.1°) to `r5/points/4H4_open.txt`. Then `flip_arc_9.7_67.1_colouring.txt` is
proper on all 183,375 edges of the complete unit-distance graph, with the pair separated:

    cat r5/points/4H4_open.txt structure/flip_arc_9.7_67.1_circle_points.txt > /tmp/arc.txt
    python -I tools/check_mono_colouring.py /tmp/arc.txt structure/flip_arc_9.7_67.1_colouring.txt --pair

## 5. Conjecture (open)

**Flip completeness.** A set of circle points, added to the open gadget, forces (0,0) and (8/9,0) to share a colour
exactly when no flip colouring separates them.

Since no flip colouring separates any arc of 10 consecutive circle points (60°), the conjecture would imply that every
such arc forces the pair. Two copies of the open gadget with such an arc would then give **r5 < 1**, by the argument
in `r5/README.md`.

We have not proved the conjecture. In the finite gadget, flips and defects reach into every neighbourhood, so it is
not a local statement. SAT proofs at the scale of the full gadget did not finish in 2 hours: even Parts' own forcing
theorem was still open for CaDiCaL after 2 hours.

## 6. Windows: the flip half (computer-assisted)

The conjecture splits into two halves for a window W of circle points. A colouring of the open gadget O plus W is
either flip on the 16-point rings of W (together with (8/9,0)) or it is not.

The first half is now a theorem for three windows: **no 4-colouring of O ∪ W that is flip on the rings of W and
(8/9,0) gives (0,0) and (8/9,0) different colours.** This is proved for:
- W = the 10 circle points from −33.6° to 26.4°;
- W = the 10 circle points from 7.1° to 67.1°;
- W = the 27 circle points from −52.9° to 120.0° (with the rings of all 54 circle points).

Each formula is unsatisfiable according to CaDiCaL and Kissat, with a DRAT proof checked by drat-trim. The formulas,
proofs and details are in `windows/README.md`.

So the 10-point window forces the pair, and r5 < 1 follows, as soon as **every 4-colouring of O is flip on the 161
points next to the window** (the ring rigidity of the gadget). That statement is open.

## Added 1 Dec 2026: all 4-colourings of Parts' lattice and the rigidity threshold

- `lattice_classification_cnf.py` writes the formula "4H4 properly 4-coloured, origin colour 0, 2H4 not flip"
  (UNSAT for CaDiCaL and Kissat, drat-trim verified: logs in `classify/`); `check_lattice_colourings.py --classify`
  checks the counting and injectivity facts; `lattice_extras.py` checks that the kernel of the class map is 8M, counts
  the colourings of the Cayley graph of M/8M (9120), the forced pairs, all unit vectors of M and the orbit counts.
- `moser_ring.py`: O_K lies in M, the classes of all unit vectors ω^a η^b modulo 8 (36 classes, η of order 6), and the
  22 essentially different colourings of the Polymath16 ring.
- `sublattices.py`: spans of fewer unit vectors (M_3, M_2, the Moser lattice, ...): their 8-periodic colourings and the
  local formulas; `--J=-2..2 --k 3 --j 2` is the radius-3 certificate for the 30-vector lattice (logs in `classify/`),
  `--J=-4..4 --k 3 --j 2` the strengthened local rigidity of 3H4. `periodic16.py`, `exotic24.py`: the 24-vector case.
- `candidates_8m.py`: the 12 points of 8M in the open gadget at distance at least 1/2 from the centre (also for 5H4).
- `flip16/`: the 16-point set Q* and its formula.
- `flip13/`: for the 16 circle points from 129.7 to 232.9 degrees (arc 103.2 < 111.5), a 13-point set ((8/9,0) and 12
  ring points): `flip_on_Q13.cnf` (4,570 clauses) is UNSAT for CaDiCaL and Kissat, DRAT proof `flip_on_Q13.drat` verified
  by drat-trim, every single deletion SAT with a checked model (`verify.log`, `../flip14/verify_qmin.py`); `scan_k*.tsv`:
  smallest flip set found for every window of 10 to 16 consecutive circle points inside 111.5 degrees
  (`scan_flip.py`, 12 random deletion orders per window).
- `flip14/`: for the window of 10 circle points from 187.1 to 247.1 degrees, a 14-point set Q' ((8/9,0) and 13 ring
  points) on which flip already forces the pair: `flip_on_Q14.cnf` (2,984 clauses) is UNSAT for CaDiCaL and Kissat, with
  the DRAT proof `flip_on_Q14.drat` verified by drat-trim; every single deletion is SAT with a checked model
  (`verify.log`, `verify_qmin.py`, run from a copy with `runs/mono/4H4_open1.txt`). So r5 < 1 would follow from: every
  4-colouring of the open gadget is flip on these 14 points.
