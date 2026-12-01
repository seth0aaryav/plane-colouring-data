"""
All 4-colourings of Parts' lattice are flip colourings: a self-contained check (needs data/polymath_4h4/H4.txt and PySAT).

Setting and notation as in structure/check_ring_rigidity.py: H4 is the origin and the 54 unit vectors, M their Z-span,
rho_P and rho_P' the reductions modulo the two primes above 2 (values in F_4), L_c the span of the unit vectors with
residue c, and a flip colouring is z -> s(rho_w(z) + c f(z mod L_c)) with f: M/L_c -> {0, 1}.

THEOREM (to be checked). Every proper 4-colouring of the unit-distance graph of M (edges along the 54 unit vectors) is
a flip colouring.

Proof structure. Let chi be a proper 4-colouring of M.
 (A) Injectivity on H4. Two flip colourings that agree on H4 are the same colouring of M. Checked here: H4 meets every
     coset of every L_c, so its colours determine f; and the map (w, c, s, f) -> (colouring of H4) is injective up to
     the one identity (f, s) ~ (1 - f, s o (x -> x + c)), which does not change the colouring.
 (B) Gluing. For every unit vector u, in every proper 4-colouring of R_u = dH4 u (u + dH4) the colouring of
     H4 u (u + H4) is the restriction of ONE flip colouring. Checked here by SAT, one formula per u: "R_u is properly
     4-coloured, colour(0) = 0, and H4 u (u + H4) is coloured by none of the flip colourings with colour(0) = 0".
 Then for every p in M, translating chi by p (translates of flip colourings are flip colourings, and colours can be
 permuted) gives a flip colouring phi_p that agrees with chi on p + H4, unique by (A); by (B) the flip colouring that
 agrees with chi on (p + H4) u (p + u + H4) is phi_p and phi_(p+u) at once, so phi_p = phi_(p+u). M is connected
 along unit vectors, so all phi_p are one flip colouring phi, and chi(p) = phi_p(p) = phi(p) for every p.

Usage: python -I structure/check_lattice_colourings.py [--radius 3] [--units all|i,j,..] [--cnf-dir DIR] [--kissat]
"""
import itertools, os, sys, time
from pysat.solvers import Solver

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_ring_rigidity as RR                 # load_h4, residues, V4, hnf, reduce

ZERO = (0,) * 8
add = lambda p, q: tuple(a + b for a, b in zip(p, q))


def lattices(S, res):
    out = {}
    for w in (0, 1):
        for c in (1, 2, 3):
            out[(w, c)] = RR.hnf([RR.V4(s) for s in S if res[s][w] == c])
    return out


def flip_restrictions(points, LC, normalise_origin=True):
    """map: colouring tuple on `points` -> set of parameter classes (w, c, s, f mod the (f, s) identity)"""
    res = {p: (RR.residues(p) if p != ZERO else (0, 0)) for p in points}
    out = {}
    for (w, c), B in LC.items():
        lab = [RR.reduce(RR.V4(p), B) for p in points]
        keys = sorted(set(lab)); kid = {k: t for t, k in enumerate(keys)}
        for bits in itertools.product((0, 1), repeat=len(keys)):
            base = [res[p][w] ^ (c if bits[kid[l]] else 0) for p, l in zip(points, lab)]
            for sg in itertools.permutations(range(4)):
                if normalise_origin and ZERO in res and sg[base[points.index(ZERO)]] != 0:
                    continue
                col = tuple(sg[b] for b in base)
                # canonical class: (w, c, s, f) ~ (w, c, s o (+c), 1 - f); keep the lexicographically smaller
                f1 = bits; s1 = sg
                f2 = tuple(1 - b for b in bits); s2 = tuple(sg[x ^ c] for x in range(4))
                cls = (w, c) + min((s1, f1), (s2, f2))
                out.setdefault(col, set()).add(cls)
    return out, keys


def check_injective(S, LC):
    core = [ZERO] + S
    ok = True
    for (w, c), B in LC.items():
        n_cos = len(set(RR.reduce(RR.V4(p), B) for p in core))
        print(f"  prime {'PP'[w]}{chr(39) * w}, c = {c}: H4 meets {n_cos} of the 8 cosets of L_c")
        ok = ok and n_cos == 8
    rest, _ = flip_restrictions(core, LC, normalise_origin=False)
    multi = sum(1 for v in rest.values() if len(v) > 1)
    total_classes = len(set().union(*rest.values()))
    print(f"  {total_classes} flip colourings of M (parameter classes); {len(rest)} distinct colourings of H4; "
          f"colourings of H4 coming from more than one class: {multi}")
    return ok and multi == 0, total_classes


def check_parameters(S, LC):
    """(A') the colouring of H4 by a flip colouring determines (w, c) and s up to s ~ s o (x -> x + c)"""
    core = [ZERO] + S
    rest, _ = flip_restrictions(core, LC, normalise_origin=False)
    bad = 0
    for col, classes in rest.items():
        inv = {(cl[0], cl[1], min(cl[2], tuple(cl[2][x ^ cl[1]] for x in range(4)))) for cl in classes}
        bad += len(inv) > 1
    print(f"  {len(rest)} colourings of H4 by flip colourings; determined (w, c, s up to the identity) uniquely: "
          f"{len(rest) - bad}, ambiguously: {bad}")
    return bad == 0


def count_global(S, LC):
    """(C) the number of distinct flip colourings of M, exactly: evaluate every parameter set on representatives of
    all classes of M under z -> (rho_P(z), rho_P'(z), z mod L_c for all six L_c); every flip colouring is a function of
    this class, and the classes form the group generated by the images of the unit vectors."""
    import numpy as np
    keys = list(LC)
    def T(p):
        r = RR.residues(p) if p != ZERO else (0, 0)
        return r + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)
    rep = {T(ZERO): ZERO}; frontier = [ZERO]
    while frontier:
        nxt = []
        for p in frontier:
            for s in S:
                q = add(p, s); t = T(q)
                if t not in rep:
                    rep[t] = q; nxt.append(q)
        frontier = nxt
    Z = list(rep.values())
    print(f"  the classes form a group of order {len(Z)} (representatives found by closure under the unit vectors)")
    seen = set()
    for (w, c) in keys:
        rho = np.array([(RR.residues(p)[w] if p != ZERO else 0) for p in Z], dtype=np.int64)
        lab = [RR.reduce(RR.V4(p), LC[(w, c)]) for p in Z]
        ks = sorted(set(lab)); kid = {k: t for t, k in enumerate(ks)}
        cos = np.array([kid[l] for l in lab], dtype=np.int64)
        assert len(ks) == 8
        for bits in itertools.product((0, 1), repeat=8):
            fb = np.array(bits, dtype=np.int64)
            base = rho ^ (c * fb[cos])
            for sg in itertools.permutations(range(4)):
                seen.add(np.array(sg, dtype=np.int8)[base].tobytes())
    print(f"  distinct flip colourings of M: {len(seen)}")
    return len(seen)


def classification_facts(S, LC):
    """(C) the 9120 distinct flip colourings of M; (D) their restrictions to 2H4 are distinct; (E) so are their
    restrictions to 2H4 n (u + 2H4) for every unit vector u. With the SAT statement 'every proper 4-colouring of 4H4 is
    flip on 2H4' (structure/lattice_classification_cnf.py) this classifies all 4-colourings of M."""
    import numpy as np
    keys = list(LC)
    def T(p):
        r = RR.residues(p) if p != ZERO else (0, 0)
        return r + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)
    rep = {T(ZERO): ZERO}; frontier = [ZERO]
    while frontier:
        nxt = []
        for p in frontier:
            for s in S:
                q = add(p, s); t = T(q)
                if t not in rep:
                    rep[t] = q; nxt.append(q)
        frontier = nxt
    tl = list(rep); tid = {t: i for i, t in enumerate(tl)}
    G = {}
    for (w, c) in keys:
        rho = np.array([t[w] for t in tl], dtype=np.int64)
        lab = [RR.reduce(RR.V4(rep[t]), LC[(w, c)]) for t in tl]
        ks = sorted(set(lab)); kid = {k: i for i, k in enumerate(ks)}; cos = np.array([kid[l] for l in lab])
        assert len(ks) == 8
        for bits in itertools.product((0, 1), repeat=8):
            base = rho ^ (c * np.array(bits, dtype=np.int64)[cos])
            for sg in itertools.permutations(range(4)):
                v = np.array(sg, dtype=np.int8)[base]; G[v.tobytes()] = v
    G = list(G.values())
    print(f"(C) classes of M under (rho_P, rho_P', z mod L_c for all six L_c): {len(tl)}; distinct flip colourings: {len(G)}")
    def distinct(points):
        ii = [tid[T(p)] for p in points]
        return len({g[ii].tobytes() for g in G})
    H = [ZERO] + S
    B2 = {ZERO}
    for _ in range(2):
        B2 = {add(p, s) for p in B2 for s in H}
    d2 = distinct(sorted(B2))
    print(f"(D) 2H4 has {len(B2)} points; distinct restrictions: {d2} of {len(G)}")
    worst = len(G)
    for u in S:
        neg = tuple(-t for t in u)
        ov = [p for p in B2 if add(p, neg) in B2]        # 2H4 n (u + 2H4)
        worst = min(worst, distinct(ov))
    print(f"(E) smallest number of distinct restrictions to 2H4 n (u + 2H4) over the 54 unit vectors: {worst} of {len(G)}")
    ok = d2 == len(G) and worst == len(G)
    print("RESULT: (C), (D), (E) hold" if ok else "RESULT: FAILED")
    return ok, len(G)


def main():
    if "--classify" in sys.argv:
        S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res)
        classification_facts(S, LC)
        return
    if "--params" in sys.argv:
        S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res)
        print("(A') parameters from H4:", "HOLDS" if check_parameters(S, LC) else "FAILS")
        print("(C) count:"); count_global(S, LC)
        return
    d = int(sys.argv[sys.argv.index("--radius") + 1]) if "--radius" in sys.argv else 3
    which = sys.argv[sys.argv.index("--units") + 1] if "--units" in sys.argv else "all"
    cnf_dir = sys.argv[sys.argv.index("--cnf-dir") + 1] if "--cnf-dir" in sys.argv else None
    solvers = ["cadical195"] + (["kissat404"] if "--kissat" in sys.argv else [])
    S = RR.load_h4()
    res = {s: RR.residues(s) for s in S}
    assert all(r[0] and r[1] for r in res.values())
    LC = lattices(S, res)
    print("(A) injectivity on H4")
    okA, nflip = check_injective(S, LC)
    print(f"(A) {'HOLDS' if okA else 'FAILS'}")
    ball = {ZERO}; fr = {ZERO}
    for _ in range(d):
        fr = {add(p, s) for p in fr for s in S} - ball
        ball |= fr
    print(f"{d}H4: {len(ball)} points")
    units = list(range(len(S))) if which == "all" else [int(t) for t in which.split(",")]
    allB = True
    for ui in units:
        u = S[ui]; t0 = time.time()
        R = ball | {add(u, p) for p in ball}
        P = sorted(R); idx = {p: i for i, p in enumerate(P)}; n = len(P)
        x = lambda i, col: 4 * i + col + 1
        cls = [[x(i, col) for col in range(4)] for i in range(n)]
        ne = 0
        for p in P:
            i = idx[p]
            for s in S:
                j = idx.get(add(p, s))
                if j is not None and j > i:
                    ne += 1; cls += [[-x(i, col), -x(j, col)] for col in range(4)]
        cls.append([x(idx[ZERO], 0)])
        X = [ZERO] + S + [add(u, s) for s in S if add(u, s) not in set([ZERO] + S)]
        X = list(dict.fromkeys(X))
        rest, _ = flip_restrictions(X, LC)
        for col in rest:
            cls.append([-x(idx[p], k) for p, k in zip(X, col)])
        if cnf_dir:
            os.makedirs(cnf_dir, exist_ok=True)
            with open(os.path.join(cnf_dir, f"glue_u{ui:02d}_r{d}.cnf"), "w") as f:
                f.write(f"p cnf {4 * n} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
        line = f"u{ui:02d}: R has {n} points, {ne} edges; |H4 u (u+H4)| = {len(X)}; {len(rest)} flip colourings excluded;"
        okU = True
        for name in solvers:
            t1 = time.time()
            with Solver(name=name, bootstrap_with=cls) as sv:
                r = sv.solve()
            line += f" {name}: {'UNSAT' if r is False else 'SAT'} ({time.time() - t1:.0f}s)"
            okU = okU and r is False
        print(line, flush=True)
        allB = allB and okU
    print(f"(B) gluing {'HOLDS' if allB else 'FAILS'} for the {len(units)} unit vector(s) checked")
    if okA and allB and which == "all":
        print(f"RESULT: every proper 4-colouring of the unit-distance graph of M is one of the {nflip} flip colourings")


if __name__ == "__main__":
    main()
