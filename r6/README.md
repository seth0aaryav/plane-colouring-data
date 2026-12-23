# Five colours in a disk of radius 1.08

Write r6 for the infimum of the radii of disks that contain a finite unit-distance graph that is not 5-colourable.

**Result.** Every finite unit-distance graph inside an open disk of radius 1.08 is 5-colourable, so r6 ≥ 1.08.

## The colouring

The open disk D of radius 1.08 is cut by the unit circles about nine points. These are three equilateral triples,
each with D3 symmetry about the origin:
- radius 1/sqrt3 at angles 90°, 210° and 330°: a unit triangle;
- radius sqrt3/2 at angles 150°, 270° and 30°;
- radius 1 at angles 150°, 270° and 30°.

The 57 faces of this arrangement inside D get 5 colours. `colouring_R1.08.json` lists the centres (as floats and as
exact expressions), and for each face an interior point and its colour. Points on the circles stay uncoloured.

Each colour class is a union of open faces and contains no two points at distance one. That gives the result: a
finite unit-distance graph in D can be moved by a small translation so that no vertex lies on a circle, and then
the face colours colour it properly.

## Checking

    python -I verify_disk.py colouring_R1.08.json 50

`verify_disk.py` needs only mpmath. It rebuilds the arrangement in 50-digit arithmetic from the exact centres and
identifies every face by its sign vector. Two faces F, G of the same colour satisfy one of:
- min dist(F, G) ≥ 1;
- max dist(F, G) ≤ 1.

For one face this means diameter ≤ 1. These extremes are attained at critical pairs of boundary arcs: endpoints,
nearest or farthest points on the other circle, the line of centres, and intersections.

Output (`verify_output.txt`): 57 faces, 0 violations. 48 pairs sit at distance exactly one in the limit. These come
from exact unit distances in the construction, for example a corner of a face at a circle centre facing an arc of
that circle, and they agree with 1 to 40 digits. They are allowed because the faces are open.

## Upper bound

Assume the proofs in OpenAI (2026), *The Euclidean plane is not five-colorable*, are correct as written. Then every
disk of radius larger than 2 + 1/sqrt3 = 2.5773... contains a finite unit-distance graph that is not 5-colourable.
This upper bound depends on how those proofs read the colouring, not only on their stated theorem, so it is listed
here as conditional. It has not been peer reviewed.

## Earlier and better

A 5-colouring of a larger disk, of radius 1.158086135, was found by Tom Sirgedas and computed by Aubrey de Grey in the comments
to the fifteenth Polymath16 thread (7 and 8 January 2020); the one known before had radius 1.090961732. So 1.08 is not the
best known bound. This folder adds a colouring with an exact description and a checker.
