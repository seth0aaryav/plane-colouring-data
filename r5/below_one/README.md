# The exact value of r5

Here r5 is the infimum of the radii of disks that contain a finite unit-distance graph that is not
4-colourable. Polymath16 proved 0.86947 < r5 ≤ 1. The upper bound comes from 4H4 in the closed unit disk; see
[the r5 data](../README.md).

**Main theorem (exact value).** Assume Theorem R (below). Then

    r5 = R* = sqrt(4/3 - 1/sqrt3) = 0.8694728656742...

More precisely:
- every finite unit-distance graph inside a closed disk of radius R* is 4-colourable. The open disk follows from the
  three-circle colouring (Proposition 5), and a short rotation argument handles the boundary circle. So the
  infimum that defines r5 is not attained;
- for every R > R*, the open disk of radius R contains a finite unit-distance graph with real algebraic
  coordinates that is not 4-colourable.

Polymath16 had 0.86947 < r5 ≤ 1; this determines r5. The second part is the statement (*) below, which says that for
R > R* the disk D_R has no four disjoint open unit-distance-free sets with dense union. It is combined with
Theorem 2 below, the transfer step that uses Theorem R.

The proof of (*) is topological, using unit circles about "strong points" where three or four colours meet, plus
two numerical inequalities:
- **N4.** For every unit equilateral triangle T with all vertices in D_{R1}, where R1 = R* + 10⁻³, R_II(T) ≤ R*.
  Here R_II(T) is the least radius at which the three-circle colour table about T forces a same-colour unit pair.
  Equality holds only for the centred triangle. The certificate proves the sharper bound
  R_II(T) ≤ R* - κ|g| - |g|²/10 for 0 < |g| < 1/sqrt3, where κ = (1 - 1/(2 sqrt3))/(2R*) = 0.40906 and g is the
  centroid of T.
- **(†\*).** For every R in (R*, R* + 10⁻³], 360° - c(r+) - 2G(R; r+) > 0. Here c(ρ) = 2 arcsin(1/(2ρ)) and G is
  a maximum over a two-parameter family of cut angles of the circles about strong points near the rim. The margin
  tends to 0 at two corners as R decreases to R*, and is handled there by a local analysis with exact values in
  Q(sqrt3).

N4 also has a proof by hand, with constants checked in interval arithmetic. The computer is needed only for (†\*).
Without (†\*), the same argument still gives, by hand and assuming Theorem R, the bound
r5 ≤ sqrt(3/2 - 1/sqrt2) = 0.89044...

It is enough to check R just above R*, because a colouring of D_R restricts to D_R' for every R' < R. The
certificates are in [certificates_exact](certificates_exact/). (†\*) is certified twice, by two implementations
that share no code. Every run, and every negative control, is reproducible.

Status: these are statements only. The proofs are not part of this repository, and they have not been
peer reviewed. The checks for the three-circle colouring are in [three_circle](../three_circle/).

## Notation

- D is the open unit disk, and D_R is the open disk of radius R about the origin.
- A set is unit-distance-free if it contains no two points at distance one.
- A weak measurable k-colouring of an open set Ω is a partition of Ω, up to a null set, into Borel sets
  E_1, ..., E_k such that

      sum_i ∫∫ 1_{E_i}(x) 1_{E_i}(x + u) dσ(u) dx = 0,

  where σ is arc length on the unit circle and the indicators vanish outside Ω. In words: for almost every
  pair (x, u) with |u| = 1, the points x and x + u do not lie in the same E_i.

## Statements

**Theorem 1.** There is a finite unit-distance graph with real algebraic coordinates, contained in the open
unit disk, that is not 4-colourable. Consequently r5 < 1.

The argument is not constructive. It gives no explicit graph, no vertex count and no explicit radius below 1.
It uses one external input, Theorem R below.

**Theorem 1′ (explicit bound).** Assuming Theorem R, the open disk of radius 0.945 contains a finite
unit-distance graph that is not 4-colourable. Consequently r5 < 0.945.

This follows the same route as Theorem 1. The difference is that the topological step (Theorem 3 below) is extended
from the unit disk to D_R with R = 0.945. That extension needs three numerical facts about unit circles centred in
D_R, which are certified by interval arithmetic in [certificates](certificates/). Write
r± = (1 ± sqrt(4R² - 3))/2, A_R = {r- < |x| < r+}, and c(ρ) = 2 arcsin(1/(2ρ)) for the angle subtended by a
chord of length one on the circle |x| = ρ.

- **N1.** Take a unit equilateral triangle with all vertices in the closed disk of radius R and at least one vertex in
  A_R, and a point q with r+ ≤ |q| ≤ R. Then the unit circle about some vertex meets the unit circle about q at a
  point x with |x| < R.
- **N2.** Take two points p, q with r+ ≤ |p|, |q| ≤ R whose unit circles do not meet inside D_R. Then the angle
  between p and q, seen from the origin, is less than 2.53°.
- **N3.** Take either such a triangle or any three points with radii in [r+, R]. Then for some ρ in
  (max(r-, 1/2), r+), the circle |x| = ρ contains an arc longer than c(ρ) that meets none of the three unit circles
  about the given points.

**Theorem 1″ (sharper explicit bound).** Let R_T = sqrt(1 - R* + R*²) = 0.9415467054... This is the radius at
which r+(R_T) = R*. Assuming Theorem R, for every R > R_T the open disk D_R contains a finite unit-distance graph
that is not 4-colourable. Consequently r5 ≤ R_T.

This uses the same argument as Theorem 1′, with N1-N3 certified uniformly for all R in (R_T, 0.9416468] and with a
local lemma at the centred unit triangle, where the margin tends to zero as R decreases to R_T. Excluding every R
in that range is enough, because a colouring of D_R restricts to D_R' for R' < R.

The certificates in [certificates_sharp](certificates_sharp/) were written independently of those for Theorem 1′.
They use exact integer fixed-point interval arithmetic and no floating point in any certified quantity.

**Theorem 2.** For every R > 0, the disk D_R contains a finite unit-distance graph that is not 4-colourable
if and only if D_R has no weak measurable 4-colouring. Consequently r5 is the largest R such that D_R has a
weak measurable 4-colouring. One direction uses Theorem R: that no weak measurable 4-colouring gives such a
graph.

**Theorem 3.** This one uses no external input. There are no four pairwise disjoint open sets U_1, U_2, U_3,
U_4 in D, each unit-distance-free, whose union is dense in D.

**Corollary 4.** D is not the union of four relatively closed subsets of D, none of which contains two points
at distance one.

**Proposition 5 (the three-circle colouring).** Let R* = sqrt(4/3 - 1/sqrt3) = 0.8694728656742...
- For 0 < R ≤ R*, the four classes of the three-circle colouring, intersected with D_R, are disjoint open
  unit-distance-free sets whose union is D_R minus finitely many circular arcs.
- For R > R*, one class contains two points at distance one.
- So r5 ≥ R*. This agrees with the lower bound 0.86947 of Polymath16.

Exact identities at R*, an explicit pair for every R > R* and a random search are in
[three_circle](../three_circle/).

**Conjecture.** r5 = R*. By Theorem 2 this says that no open disk of radius larger than R* has a weak
measurable 4-colouring. Theorem 3 gives this at radius 1 only; the radii between R* and 1 are open.

## Conditional bound for six colours

Write r6 for the infimum of the radii of disks that contain a finite unit-distance graph that is not
5-colourable.

**Claim.** Assume the proofs in OpenAI (2026) are correct as written, together with Theorem R. Then every open
disk of radius larger than 2 + 1/sqrt3 = 2.5773... contains a finite unit-distance graph that is not
5-colourable. So r6 ≤ 2 + 1/sqrt3.

This depends on how those proofs read the colouring, not only on their final statement.
- Every step reads the colouring only within distance about 2 of a centre point.
- A covering lemma sets the radius: a cover of a closed disk of radius ρ by relatively open sets, with every
  point in at most two of them, has a member of diameter at least sqrt3·ρ.

## External input

Theorem R is the rigidity theorem of OpenAI (2026). Let D be the dual group of the algebraic numbers, taken
with the discrete topology. Let ν be a probability measure on D with two properties:
- ν is invariant under multiplication by every algebraic number of modulus one;
- ν gives measure zero to the subgroup of characters z ↦ exp(i⟨ξ, z⟩), ξ in the plane.

Then ν is Haar measure. OpenAI's repository contains a Lean formalisation of this statement:
`OAI.PlaneFiveColor.Spectral.wild_fourier` in `lean/OAI`. It has not been rebuilt for this repository.

## References

- OpenAI, The Euclidean plane is not five-colorable (23 September 2026), https://github.com/openai/math.
- D. H. J. Polymath, On the chromatic number of circular disks and infinite strips in the plane,
  Geombinatorics 30(4) (2021), 190-201.
- N. G. de Bruijn and P. Erdős, A colour problem for infinite graphs and a problem in the theory of relations,
  Indag. Math. 13 (1951), 369-373.
