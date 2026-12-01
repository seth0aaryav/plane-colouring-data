"""
Does the arithmetic F_4 colouring EXPLAIN the natural colours? (30 Nov 2026, testing idea 113)

For each search colouring: find the prime (P or P') and the two colour permutations s1, s2 such that the colouring of
the open points is s1(rho(z)) on one region and s2(rho(z)) on another (the two "phases"). Then for every circle
point q: is the natural colour nu(q) (the colour missing from its ring) equal to s(rho(q)) for the phase s that
covers its ring? And: is the rotation law's s (1 or 2) determined by the prime? And: is s2 o s1^-1 a translation of
F_4 (x -> x + c, the only fixed-point-free affine maps)?
Usage: python -I tools/phase_check.py
"""
import collections, itertools, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import f4_colouring as F4, nu_witness as NW, law_local as LL, pair_cegar as PC, orbit_law as OL

ADD = [[a ^ b for b in range(4)] for a in range(4)]          # F_4 addition on 2-bit codes (bit0 = 1, bit1 = w)


def main():
    O, n, SP, nb, adj = LL.setup()
    R = np.array([F4.residues(p) for p in O], dtype=np.int8)
    RS = {q: F4.residues(q) for q in SP}
    C = NW.load(n); m = len(C)
    perms = list(itertools.permutations(range(4)))
    G = np.ones(n, dtype=bool); G[PC.Z0] = False
    ring = {q: [i for i in nb[q] if i != PC.Z0] for q in SP}
    SPk = [q for q in SP if OL.kof[q] <= 2]

    def best(c, res, mask):
        T = np.zeros((4, 4), dtype=np.int64); np.add.at(T, (res[mask], c[mask]), 1)
        return max((int(sum(T[r, p[r]] for r in range(4))), p) for p in perms)

    agree = tot = pure = 0; s_vs_prime = collections.Counter(); tau_type = collections.Counter(); mixed_rings = 0
    for r in range(m):
        c = C[r]
        (a0, p0), (a1, p1) = best(c, R[:, 0], G), best(c, R[:, 1], G)
        w, s1 = (0, p0) if a0 >= a1 else (1, p1)
        res = R[:, w]
        in1 = G & (np.array(s1, dtype=np.int8)[res] == c)
        _, s2 = best(c, res, G & ~in1)
        in2 = G & ~in1 & (np.array(s2, dtype=np.int8)[res] == c)
        inv1 = {s1[i]: i for i in range(4)}
        tau = tuple(inv1[s2[i]] for i in range(4))            # phase 2 = s1 o tau o rho
        trans = [x for x in range(1, 4) if all(tau[i] == ADD[i][x] for i in range(4))]
        tau_type["translation by " + "1ww2"[trans[0]] if trans else "not a translation"] += 1
        # natural colours versus the phase colour of each circle point
        for q in SP:
            rq = ring[q]; cols = set(int(c[i]) for i in rq)
            if len(cols) != 3:
                continue
            nu = ({0, 1, 2, 3} - cols).pop()
            f1, f2 = in1[rq].mean(), in2[rq].mean()
            mixed_rings += (0.1 < f1 < 0.9)
            s = s1 if f1 >= f2 else s2
            agree += (nu == s[RS[q][w]]); tot += 1
        # rotation law s for this colouring
        nuv = {}
        for q in SP:
            cols = set(int(c[i]) for i in ring[q]); nuv[q] = ({0, 1, 2, 3} - cols).pop() if len(cols) == 3 else None
        ok = [sv for sv in (0, 1, 2) if all(nuv[q] == nuv[LL.rho(SP, q, sv)] for q in SPk)]
        s_vs_prime[(("P", "P'")[w], tuple(ok))] += 1
        pure += (in1[G].mean() > 0.99)
    print(f"{m} search colourings of the open gadget")
    print(f"  natural colour nu(q) == arithmetic colour of q in the phase covering its ring: {agree} of {tot} circle points "
          f"({100 * agree / tot:.2f}%); rings split between phases: {mixed_rings}")
    print(f"  rotation law s by prime: {dict(s_vs_prime)}")
    print(f"  phase-2 vs phase-1 relation: {dict(tau_type)}")
    print(f"  colourings that are a single phase (>99%): {pure}")


if __name__ == "__main__":
    main()
