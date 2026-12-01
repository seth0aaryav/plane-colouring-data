"""
Formula for the classification of all 4-colourings of Parts' lattice (1 Dec 2026).

CLAIM. Every proper 4-colouring of the unit-distance graph of M (edges along the 54 unit vectors) is a flip colouring,
and M has exactly 9120 of them.

Proof structure.
 (i)  [this formula, SAT solver + DRAT] In every proper 4-colouring of 4H4 (222,379 points) the colouring of 2H4
      (1,459 points) is the restriction of a single flip colouring of M. The formula: "4H4 properly 4-coloured,
      colour(0) = 0, and 2H4 is NOT flip", where flip on 2H4 means: for some prime w, c in F_4*, permutation s and
      f: M/L_c -> {0,1}, every z in 2H4 has colour s(rho_w(z) + c f(z mod L_c)). NOT flip: for each of the 144 triples
      (w, c, s), some coset C of L_c has a point off s(rho_w) and a point off s(rho_w + c) inside 2H4.
 (ii) [structure/check_lattice_colourings.py and the overlap computation] The 9120 distinct flip colourings of M
      restrict injectively to 2H4 n (u + 2H4) for each of the 54 unit vectors u.
 (iii) For a proper 4-colouring chi of M and p in M, by (i) applied to the translate of chi by p (after permuting the
      colours; flip colourings are closed under translation and colour permutation) some flip colouring phi_p agrees
      with chi on p + 2H4; by (ii) it is unique, and phi_p and phi_(p+u) agree with chi on (p + 2H4) n (p + u + 2H4),
      so phi_p = phi_(p+u). M is connected along unit vectors, so all phi_p are one flip colouring phi = chi.

Usage: python -I structure/lattice_classification_cnf.py OUT.cnf
"""
import itertools, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as RR
from check_lattice_colourings import lattices, ZERO, add


def main():
    out = sys.argv[1]
    S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res)
    H = [ZERO] + S
    balls = [{ZERO}]
    for _ in range(4):
        balls.append({add(p, s) for p in balls[-1] for s in H})
    B2, B4 = balls[2], sorted(balls[4])
    idx = {p: i for i, p in enumerate(B4)}; n = len(B4)
    x = lambda i, col: 4 * i + col + 1
    # NOT-flip encoding on 2H4 with the cosets of L_c as components
    K = sorted(B2)
    rho = {p: (RR.residues(p) if p != ZERO else (0, 0)) for p in K}
    aux = []; top = 4 * n
    nf = []
    for (w, c), B in LC.items():
        lab = {p: RR.reduce(RR.V4(p), B) for p in K}
        cos = {}
        for p in K: cos.setdefault(lab[p], []).append(p)
        for s in itertools.permutations(range(4)):
            ds = []
            for C, ps in cos.items():
                top += 1; d = top; ds.append(d)
                nf.append([-d] + [-x(idx[p], s[rho[p][w]]) for p in ps])
                nf.append([-d] + [-x(idx[p], s[rho[p][w] ^ c]) for p in ps])
            nf.append(ds)
    exact = [[-x(idx[p], y), -x(idx[p], z)] for p in K for y, z in itertools.combinations(range(4), 2)]
    edges = []
    for p in B4:
        i = idx[p]
        for s in S:
            j = idx.get(add(p, s))
            if j is not None and j > i:
                edges.append((i, j))
    nedges = len(edges)
    ncl = n + 4 * nedges + 1 + len(exact) + len(nf)
    with open(out, "w") as f:
        f.write(f"p cnf {top} {ncl}\n")
        for i in range(n):
            f.write(" ".join(str(x(i, col)) for col in range(4)) + " 0\n")
        for i, j in edges:
            for col in range(4):
                f.write(f"{-x(i, col)} {-x(j, col)} 0\n")
        f.write(f"{x(idx[ZERO], 0)} 0\n")
        for c in exact + nf:
            f.write(" ".join(map(str, c)) + " 0\n")
    print(f"wrote {out}: 4H4 {n} points, {nedges} edges, 2H4 {len(K)} points, {len(nf)} NOT-flip clauses; "
          f"{top} variables, {ncl} clauses")


if __name__ == "__main__":
    main()
