# The three-circle colouring and the radius R*

Let p1, p2, p3 be the vertices of the unit equilateral triangle centred at the origin, with p1 = (0, 1/sqrt3),
and let C_i be the unit circle about p_i. The three-circle colouring has four colours:
- colour 0 is the set of points inside all three circles;
- colour i is the set of points inside C_i only, together with the points inside the two circles other than
  C_i only.

Points on the circles are left uncoloured.

Let R* = sqrt(4/3 - 1/sqrt3) = 0.8694728656742... For R ≤ R* the four classes, intersected with the open disk
D_R, are open, unit-distance-free, and cover D_R up to finitely many arcs. For R > R* the class "inside C_1 only"
contains two points at distance one. This gives r5 ≥ R*, which agrees with the Polymath16 lower bound 0.86947.
For the statements around this, see [below_one](../below_one/).

## Files

| File | What it checks | Kind |
|---|---|---|
| `check_three_circle.py` | Exact identities in Q(sqrt3) at R* (Part 1); an explicit same-colour pair at distance one for every R > R* (Part 2); a random search for same-colour unit pairs (Part 3) | Parts 1-2 exact, Part 3 numerical |
| `check_three_circle.out` | Output of `python -I check_three_circle.py 1000000` | Log |
| `placement_search.py` | Moves and rotates the triangle inside D_R and maximises a margin. The margin is zero or positive when the colouring is valid, and negative when some class contains two points at distance one | Numerical |
| `placement_search.out` | Output of `python -I placement_search.py` | Log |

What Part 1 shows exactly:
- The points q± = (±1/2, 1 - 1/(2 sqrt3)) lie on the circle |z| = R*.
- q+ lies on C_3 and q- lies on C_2. Both lie strictly inside C_1.
- |q+ - q-| = 1.

These two points are the ends of the rim arc of the class "inside C_1 only", so that arc has chord exactly one at
R = R*.

Some pairs in the same class are at distance exactly one in the limit, for every R. One example is the corner
p1 of "inside C_1 only" and the arc of C_1 that bounds "inside C_2 and C_3 only". These pairs are allowed because
the classes are open, so the margin in `placement_search.out` is 0, up to sampling error, for R ≤ R*.

For R from R* + 0.0005 to 0.88, no placement found has margin ≥ 0, and the best placements found are centred.
This supports the conjecture r5 = R*, but it does not prove it.

## Running

    python -I check_three_circle.py          # about a minute
    python -I placement_search.py            # slower: random starts and Nelder-Mead for each radius

Both use numpy; `placement_search.py` also uses scipy (see `requirements-check.txt` at the repository root).
