# Three alternating sectors cannot stay monochromatic near the rim

Join two points of the open unit disk when they are exactly one unit
apart. A proper colouring gives different colours to each such pair.

**Theorem.** Fix any $0<b<1$. In the band $b<r<1$, take the three open
sectors of angular width $60^\circ$ centred on the rays at $0^\circ$,
$120^\circ$ and $240^\circ$. No proper four-colouring of the disk can
make each of these sectors monochromatic. The other three sectors are
unrestricted, and the whole configuration can be rotated.

This excludes a class of boundary conditions, even in arbitrarily thin
bands. Whether the open disk admits a proper four-colouring remains open.
The argument assumes no regularity of the colour classes.

## Proof

On a circle of radius just below one, a unit chord subtends an angle
just above 60 degrees. Each pair of the three sectors admits every
angular separation strictly between 60 and 180 degrees. Thus their
three colours must be distinct. Call them A, B and C in order, and
denote the remaining colour by D. In what follows angles are in degrees.

### Force D near the centre

Let $z$ be on the 180-degree ray at radius $0<t<1-b$. It has a unit
neighbour of colour A at radius $1-t$ on the 0-degree ray. Choose
$0<e<30$ with $\sin e=t/4$. The directions $90+e$ and $270-e$ lie
strictly inside the angular ranges of B and C. At radius $s$ on either
of these rays, the squared distance to $z$ is

$$f(s)=t^2+s^2-t^2s/2.$$

Since $f(1-t)<1$ and $f(1)>1$, both B and C occur at unit distance
from $z$ inside the prescribed band. Hence $z$ has colour D. The same
argument on rotating by 120 and 240 degrees forces D at all radii
$0<t<1-b$ on the other two rays of directions 300 and 60.

### Recover six narrower wedges

Take a point $x$ at radius $r$ close to one and angle $60+\phi$ with
$|\phi|\le20$. Its unit neighbours at radius $u$ have angular
separation from $x$ given by

$$\arccos\left(\frac{r^2+u^2-1}{2ru}\right).$$

For $r,u$ sufficiently close to one from below this lies between 60
and 65 degrees. Choosing $u>b$ therefore supplies neighbours of both
colours A and B.

The angle between $x$ and the 180-degree ray lies between 100 and 140
degrees. Its squared distance to radius $t$ on that ray is at least

$$r^2+t^2+2rt\sin(10^\circ).$$

At $t=(1-b)/2$ this exceeds one for $r$ sufficiently close to one,
uniformly in $\phi$. At zero the squared distance is less than one.
Thus $x$ has a unit neighbour of colour D and must be C. Rotating the
argument gives six wedges of half-width 20 degrees in a common outer
band, with colours A, C, B, A, C, B around the circle.

### Carry the wedge colours inward

Call a point central to its wedge when its angular offset $\phi$ from
the wedge axis satisfies $|\phi|\le4$. Choose $b_0$ strictly within the
common band with $b_0>1/2$. We know the intended colour of every such
point at radius at least $b_0$.

Consider a central point $x$ at radius $1/2\le r\le b_0$. Unit
neighbours at radii approaching one have angular separation approaching
$\arccos(r/2)$. Since $\arccos(1/4)-60^\circ+4^\circ<20^\circ$,
we can choose two such neighbours strictly inside the adjacent outer
wedges. This rules out both adjacent wedge colours for $x$.

Let $z$ be opposite $x$ at radius $t=1-r$, so that $x$ and $z$ are
unit neighbours. Give $z$ three further unit neighbours.

* At angles $\pm120^\circ$ relative to $z$, two neighbours have the
  same offset $\phi$ in the wedges adjacent to that of $x$.
* In the wedge of $x$, choose a neighbour with offset $\phi-4^\circ$
  for nonnegative $\phi$ and $\phi+4^\circ$ otherwise.

In all three cases the neighbour is central to its wedge and its radius
$s$ solves

$$s^2+2cts+t^2=1,$$

where $c=1/2$ in the first two cases and $c=\cos(4^\circ)$ in the third.
The left side is below one at $s=r$ and above one at $s=1$. The positive
root depends continuously on $r$. Thus $s-r$ has a positive minimum $d$
over both choices and the compact interval $[1/2,b_0]$.

If the intended colours are known at central points of radius at least
$R$, these three neighbours force $z$ to be D whenever
$\max(1/2,R-d)\le r<R$. Now $x$ sees D and the two adjacent wedge
colours, so it has its intended colour. Descending in finitely many steps
reaches radius $1/2$. Two opposite points there on the axes have the
same colour yet are a unit apart. This proves the theorem.

### Deviations from a proposed pattern

For a fixed triple of distinct colours the contradiction uses finitely
many points. Trace the dependencies back through the finitely many
radial steps to the original three open sectors. Every sufficiently
small translation of this witness stays inside the disk and keeps its
prescribed points in their original sectors.

Consequently, in any proper four-colouring let $E$ be the points in
those sectors that disagree with the prescribed colours. The finitely
many translates $E-p$, for prescribed witness points $p$, cover a
neighbourhood of zero. Thus $E$ cannot have outer area zero or be
meagre. No uniform bound independent of $b$ is asserted.

## Finite certificates

Run the checker from the repository root with Python 3 and its standard
library.

    python3 -I r5/boundary/verify.py

The checker verifies the finite examples below. The general theorem
uses the geometric argument above. **Every example is bipartite** when
the prescriptions are removed.

### A forest covering every rotation

[forest.json](forest.json) gives 14 points and eight rotations as
rational coordinate pairs. On radii above 0.652 prescribe the repeating
three-colour pattern on six sectors of width 60 degrees. For each
rotation of the sectors, some copy of the tree cannot be coloured
consistently. Its ten leaves force two adjacent vertices to take the
same colour. The checker tests all 256 assignments on the four internal
vertices and reconstructs all 104 unit edges from the 6,216 pairs of
points. All 112 points have radius less than 0.9.

Write $g=\arctan(1/15)$. At offsets $-g$ and $g$ each prescribed leaf
is strictly in the same sector, so it stays there between them. The
eight rotations have gaps smaller than $2g$ modulo 60 degrees. The
checker uses $\cos(2g)=112/113$ and a rational lower bound on
$\sqrt3$ for the wraparound gap. Shifting by 60 degrees merely
permutes the three colours. No convention for colouring boundary rays
is needed.

### Disjoint sets of prescribed points

Use integer pairs $(x,y)$ with $x^2+y^2<n^2$, scaled by $1/n$. All
scales below are odd, so every unit edge flips the parity of $x+y$.
Number the sectors by their central angle divided by 60, starting at
zero. Sector $j$ prescribes colour $j\bmod 3$ above the given radial
cutoff. Points on the sector boundaries are free.

| Scale | Cutoff | Sectors | Disjoint contradictions | Prescribed points used |
| ---: | ---: | --- | ---: | ---: |
| 425 | 0.82 | 1, 3, 5 | 2 | 7,413 |
| 325 | 0.78 | 3, 4, 5 | 1 | 3,801 |
| 425 | 0.82 | All six | 67 | 178,562 |
| 425 | 0.90 | All six | 8 | 74,616 |
| 1105 | 0.978 | All six | 1 | 63,303 |

Within each row the contradictions have pairwise disjoint sets of
prescribed points. Their internal vertices may overlap. A proper
colouring must therefore disagree with the pattern at least once per
contradiction. The consecutive-sector example in the second row only
concerns that particular grid and band.

[grids.jsonl.gz](grids.jsonl.gz) contains one JSON array per
line. Its entries give the scale, cutoff in thousandths, sector bit mask
(bit $j$ selects sector $j$), final vertex indices and ordered vertex
records. Each record starts with $x,y$. A record with no further entries
is a prescribed point. The remaining entries, if present, are zero-based
indices of earlier unit neighbours. Three distinct neighbour colours
force the fourth colour. The contradiction is either a vertex seeing all
four colours or an edge whose ends have the same forced colour. Additional
unit edges cannot undo any deduction. The checker verifies the radius,
sector membership, dependency order, unit lengths, contradictions and
disjointness directly.
