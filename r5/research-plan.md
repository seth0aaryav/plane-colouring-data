# Searching for a five-chromatic graph below radius one

An explicit finite unit-distance graph in an open unit disk would establish $r_5<1$ if it has no proper 4-colouring. Finiteness gives a strictly smaller enclosing radius at the same centre. The 31,171-vertex Polymath16 construction establishes $r_5\leq 1$ using a closed disk. [Shukla, introduction and remarks](https://arxiv.org/html/2611.06269v1).

## Prove forcing for one arc

Let $O$ be the open part of Parts’ 4H4 gadget, $W$ the 16 circle points spanning about $103.2^\circ$, and $Q$ the published 13-point set. The existing certificate rules out a proper 4-colouring of $O\cup W$ that separates $0$ from $q=(8/9,0)$ and agrees on $Q$ with any flip colouring. Every separating colouring of $O\cup W$ must therefore have a pattern on $Q$ outside that family. [The 13-point certificate and its inputs](../structure/README.md#added-1-dec-2026-all-4-colourings-of-parts-lattice-and-the-rigidity-threshold).

1. **Start with the separating formula.** Fix the colours of $0$ and $q$ to two distinct values by colour symmetry. Build the proper-colouring clauses on $O\cup W$. Test this formula alongside the version that explicitly blocks the flip restrictions on $Q$. The two formulas have the same satisfiability by the existing certificate.
2. **Partition by a small subset of $Q$.** Select ring vertices whose assignments give the most propagation. Branch on their allowed colours with both endpoint colours fixed. Merge branches by colour symmetry only when the permutation preserves those fixed colours. Use incremental SAT to explore the branches and record a checked model or a proof for each decisive outcome. For a global refutation, certify an exhaustive split and replay every leaf proof, or certify the original separating formula directly.
3. **Use a separating model to choose the next arc.** Check the model against the exact graph. Keep its colouring on $O$ and test which other boundary windows admit an extension of that colouring with the endpoints still separated. One checked extension can eliminate several windows. Apply the same split to the 10-point window supported by the 14-point certificate as a comparison. [Boundary extension method](README.md), [14-point certificate](../structure/flip14/verify.log).

A forcing arc gives two copies of the gadget, one rotated about $0$ so that the two images of $q$ are one unit apart. Their boundary points fit in an open semicircle because the width of the arc plus the rotation angle is less than $180^\circ$. Choose a direction with positive dot product against every boundary point and shift the centre a small distance that way. The boundary distances decrease while the finitely many interior points retain positive slack. Certify the resulting centre and a radius below 1 with exact arithmetic. [Spindling and the boundary condition](README.md).

## Search open disks in a finite point set

The direct search can share work across nearby centres. Fix a finite pool of exact points and build its unit-distance graph once. A point $p$ is eligible for the open unit disk centred at $c$ exactly when $c$ lies inside the open unit disk centred at $p$. In centre space, the arrangement of these circles partitions the plane into cells of constant membership. Any set realised on a circle boundary is contained in the membership set at a sufficiently small generic perturbation, since every included point has strict slack. This makes the inclusion-maximal sets from the open cells sufficient for an exhaustive search of that pool.

- Start with centre regions that retain the most vertices from a known non-4-colourable core. Peel degree-at-most-three vertices from each candidate. Four-colourability is preserved because a colouring of the remainder extends in reverse deletion order.
- Reuse a SAT instance with an activation variable per vertex. On inactive vertices force all colour literals false. On active vertices require a colour and retain the fixed edge constraints. Solve under the activation pattern for each centre. A checked proper 4-colouring also settles all subsets of that candidate.
- On the first refutation, extract candidate core vertices and rebuild the exact induced graph. Use fresh solver instances on that graph and check a proof independently. This separates search-time assumptions and symmetry reductions from the result that others verify.

## Evidence for a result

Record exact point coordinates, the disk centre and a certified radius strictly below 1, the unit edges recomputed from the points, a checked 5-colouring, and a replayable proof that the exact graph has no 4-colouring. Run two independent solvers on the final point file. Checked 4-colourings covering every maximal candidate settle 4-colourability throughout the specified finite pool.
