# Three rounds of component swaps cannot join two reflected graphs

This unit-distance graph has **122,011 vertices and 704,036 edges** strictly inside an open unit disk. A seven-vertex spindle gives a lower bound of four colours. A checked colouring gives an upper bound of five. **Whether four colours suffice remains unresolved.**

## What the six certificates prove

Start with the four-colouring on the first 61,006 vertices of `five.colours`. A round partitions the four colours into two pairs. For each pair, take the subgraph induced by its colours and swap those colours on any selection of connected components. The pairing can change between rounds. Global permutations of colour names are free.

**After at most three rounds, all 18 connecting vertices on this half still have the colour of the origin.** The result also applies to its reflected copy. The two halves share the origin, so applying up to three rounds on each half leaves every connecting edge monochromatic. If a proper four-colouring of the whole graph exists and one half is obtainable in three rounds, all 18 connecting vertices on the other half must differ from the origin.

## Geometry

Take the union of three copies of Parts' closed unit disk 4H4 graph at angles 0 and ±α, where cos α = √33/6 and sin α = √3/6. Remove duplicates and keep points strictly inside the unit disk centred at (5√7, 9)/160000. A row (a,b,c,d) in `side.txt` denotes ((a+b√33)/15552, (c√3+d√11)/15552).

Reflect this half by σ(z) = (47 + 45i√7) conjugate(z)/128, which fixes the disk centre. Append the reflected vertices in the original order, skipping the repeated origin at zero-based index 30494. The first half has 352,009 edges in `edges.npy`. Each row (u,v) in `cross.txt` connects vertex u to the reflection of vertex v. These 18 edges and the two internal edge sets exhaust the unit-distance pairs.

## Why the certificates suffice

Represent a pairing by a bit A and let M(A) be the edges on which A agrees. A round chooses a bit B that differs along every edge in M(A). Each component admits two choices of orientation, including an isolated vertex. Each of the three initial pairings has 584 components, hence 2^584 labelled choices for the first round.

The colour after that round is the pair (A,B). A new pairing retains B or A XOR B up to complementation, and both possibilities are covered as B varies. Consecutive rounds retaining the same partition combine into one. Applying the same argument again gives successive colours (A,B), (B,C), (C,D). Complementing any bit to make it true at the origin preserves all equality constraints.

All connecting vertices lie in the same part of the origin's component in M(A) for each initial pairing, so their B bits agree with the origin. For each pairing the depth-two certificate rules out a differing C bit at any connecting vertex. The depth-three certificate does the same for D. Each adjacent pair of bits must distinguish the endpoints of every edge. Four clauses exclude the four possible ways the two bits can both agree across an edge. A final clause requires some connecting vertex to differ in the last bit.

**Odd-cycle consequence.** For a proper four-colouring of one half that separates any connecting vertex from the origin, choose any pairing C of that colouring and any starting pairing A. The union of M(A) and M(C) must contain an odd cycle. Otherwise a bipartition B of the union would give valid pairs (A,B), (B,C) and (C,D), with D completing the target colouring. This contradicts the certificates. All nine choices must therefore give odd cycles on at least one half of any full four-colouring.

## Verification

Run from the repository root with NumPy and python-sat installed and Python assertions enabled.

```sh
python -I r5/mirror/audit.py
python -I r5/mirror/layers/audit.py
```

The first command checks the exact placement, enumerates all unit edges using interval bounds and radical arithmetic, and verifies the five-colouring. The second checks the spindle and reconstructs the three starting partitions. It validates each compact core clause against the graph and checks every retained lemma by reverse unit propagation with Glucose. The six cores and proofs were extracted with DRAT-trim from CaDiCaL refutations. The hashes in `layers/audit.json` refer to decompressed data. The repository checksums cover the compressed files as stored.
