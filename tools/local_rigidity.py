"""
Local rigidity of Parts' gadget (30 Nov 2026, step 1 of a proof route for flip completeness).

LOCAL ARITHMETICITY at a point z: the colours of z's neighbours z+u depend only on the residue rho_w(u) of the
direction u modulo a prime w above 2 (for w = P or w = P'); same-residue neighbours are never adjacent, so this is a
non-trivial "forced equal" statement.
(a) data: how often does it hold at ring points / high-degree points in the 209 search colourings?
(b) proof attempt: for a point z0, take the patch of all points within graph distance k of z0 and ask CaDiCaL for a
    4-colouring of the patch in which N(z0) is a function of NEITHER rho_P NOR rho_P'. UNSAT = the local lemma holds
    at z0 (in the whole gadget too, since the patch is a subgraph). SAT = the lemma fails in that patch.
Usage: python -I tools/local_rigidity.py [--k 1,2,3] [--points 6] [--seconds 120]
"""
import itertools, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import f4_colouring as F4, nu_witness as NW, law_local as LL, pair_cegar as PC
from pysat.solvers import Solver


def dirs(O, z, j):
    return tuple(a - b for a, b in zip(O[j], O[z]))


def main():
    ks = [int(t) for t in sys.argv[sys.argv.index("--k") + 1].split(",")] if "--k" in sys.argv else [1, 2, 3]
    npts = int(sys.argv[sys.argv.index("--points") + 1]) if "--points" in sys.argv else 6
    sec = float(sys.argv[sys.argv.index("--seconds") + 1]) if "--seconds" in sys.argv else 120
    O, n, SP, nb, adj = LL.setup()
    R = np.array([F4.residues(p) for p in O], dtype=np.int64)
    ringpts = sorted({i for q in SP for i in nb[q] if i != PC.Z0})
    deg = np.array([len(a) for a in adj])
    # residue of the direction u = z' - z is rho(z') - rho(z) = XOR of codes
    def classes(z, w):
        cl = {}
        for j in adj[z]:
            cl.setdefault(int(R[j, w] ^ R[z, w]), []).append(j)
        return cl
    # (a) data
    C = NW.load(n); m = len(C)
    for name, pts in (("ring points", ringpts), ("degree >= 14", [i for i in range(n) if deg[i] >= 14 and i != PC.Z0])):
        ok = tot = 0
        for r in range(m):
            c = C[r]
            for z in pts:
                tot += 1
                ok += any(all(len({int(c[j]) for j in v}) == 1 for v in classes(z, w).values()) for w in (0, 1))
        print(f"(a) {name}: locally arithmetic in {ok} of {tot} (point, colouring) cases ({100 * ok / tot:.2f}%)", flush=True)
    # (b) proof attempts on small patches around sample ring points (highest and lowest degree first)
    sample = sorted(ringpts, key=lambda i: deg[i])
    sample = sample[:npts // 2] + sample[-(npts - npts // 2):]
    for z0 in sample:
        for k in ks:
            dist = {z0: 0}; fr = [z0]
            for s in range(k):
                nx = []
                for i in fr:
                    for j in adj[i]:
                        if j not in dist and j != PC.Z0:
                            dist[j] = s + 1; nx.append(j)
                fr = nx
            P = sorted(dist); idx = {i: t for t, i in enumerate(P)}
            x = lambda i, col: 4 * idx[i] + col + 1; top = 4 * len(P)
            cls = [[x(i, col) for col in range(4)] for i in P]
            for i in P:
                for j in adj[i]:
                    if j in idx and j > i:
                        cls += [[-x(i, col), -x(j, col)] for col in range(4)]
            cls.append([x(z0, 0)])
            for w in (0, 1):                                   # N(z0) is NOT a function of rho_w(u)
                ors = []
                for v in classes(z0, w).values():
                    for a, b in itertools.combinations(v, 2):
                        top += 1; e = top; ors.append(e)
                        cls += [[-e, -x(a, col), -x(b, col)] for col in range(4)]
                cls.append(ors)
            t = time.time(); r = None
            with Solver(name="cadical195", bootstrap_with=cls) as S:
                while r is None and time.time() - t < sec:
                    S.conf_budget(50000); r = S.solve_limited()
            v = "UNSAT - local lemma HOLDS" if r is False else ("SAT - fails in this patch" if r else "unknown")
            print(f"(b) ring point {z0} (degree {deg[z0]}), patch radius {k}: {len(P)} points -> {v} ({time.time() - t:.1f}s)", flush=True)
            if r is False:
                break


if __name__ == "__main__":
    main()
