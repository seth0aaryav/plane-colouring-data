"""
Natural colours and witnesses in Parts' gadget 4H4 (30 Nov 2026).

For a separating colouring of open 4H4 and a circle point q, the ring of q is its 16 open neighbours other than the
centre; nu(q) is the colour the ring misses (the ring always uses exactly 3 colours in every colouring found).
A WITNESS of q is an open point whose colour equals nu(q) in EVERY known colouring.
This tool asks WHY each witness relation holds, using only the known colourings (empirical, nothing here is a proof):
  local  - the witness is adjacent to ring points that show all 3 ring colours in every colouring
           (then colour(w) = nu(q) is forced once those ring points are),
  cross  - a witness of q lies in the ring of another circle point q2, which gives nu(q2) != nu(q),
  P-link - a witness of q is adjacent to a point that always has the pair point's colour, which gives nu(q) != colour(p).
Usage: python -I tools/nu_witness.py
"""
import glob, math, os, sys, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import pair_cegar as PC, orbit_law as OL, law_local as LL, far_cores_fed2 as F2


def load(n):
    files = sorted(glob.glob(os.path.join(ROOT, "runs/mono/wa_newcols/*.txt")))
    files += [f for f in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt")))
              if not ("/ext_fc" in f and not os.path.exists(f + ".ok"))]
    C = []
    for f in files:
        c = [int(x) for x in open(f).read().split()][:n]
        if len(c) == n:
            c = F2.normal(c)
            if c[PC.Z0] == 0 and c[PC.Z1] == 1:
                C.append(c)
    return np.array(C, dtype=np.int8)


def main():
    O, n, SP, nb, adj = LL.setup()
    C = load(n); m = len(C)
    F = np.array([PC.flt(p) for p in O])
    SPs = sorted(SP, key=lambda q: OL.EA[q])
    ring = {q: [i for i in nb[q] if i != PC.Z0] for q in SP}
    nu = {}
    for q in SP:
        R = C[:, ring[q]]
        nu[q] = np.array([({0, 1, 2, 3} - set(R[r].tolist())).pop() for r in range(m)], dtype=np.int8)
    wit = {q: np.nonzero(np.all(C == nu[q][:, None], axis=0))[0].tolist() for q in SP}
    Pcls = set(np.nonzero(np.all(C == 1, axis=0))[0].tolist()) - {PC.Z1}
    Pcls.add(PC.Z1)
    print(f"{m} colourings; points always coloured like p (incl. p): {len(Pcls)}")
    nloc = ncross = nplink = 0
    cross = collections.Counter(); plink = {}
    for q in SPs:
        loc = []
        for w in wit[q]:
            Nw = [r for r in ring[q] if r in set(adj[w])]
            ok = all(len(set(C[r, Nw].tolist())) == 3 for r in range(m)) if Nw else False
            loc.append((w, len(Nw), ok))
        nloc += any(ok for _, _, ok in loc)
        plink[q] = [w for w in wit[q] if any(j in Pcls for j in adj[w])]
        nplink += bool(plink[q])
        for q2 in SP:
            if q2 != q and set(wit[q]) & set(ring[q2]):
                cross[(q, q2)] += 1
    print(f"circle points with a LOCALLY explained witness (adjacent to ring points showing all 3 ring colours): {nloc} of 54")
    print(f"circle points with a witness adjacent to an always-p-coloured point (gives nu != colour(p)): {nplink} of 54")
    pairs = sorted(cross)
    print(f"ordered pairs (q, q2) with a witness of q inside the ring of q2 (gives nu(q2) != nu(q)): {len(pairs)}")
    dang = collections.Counter(round((OL.EA[b] - OL.EA[a]) % 360, 1) for a, b in pairs)
    print("   angle differences q2 - q among them:", sorted(dang.items())[:20])
    hexadj = [(a, b) for a in SP for b in SP if OL.kof[a] == OL.kof[b] and abs(((OL.EA[a] - OL.EA[b]) % 360) - 60) < 1e-6]
    print(f"   hexagon-adjacent pairs explained this way: {sum(1 for a, b in hexadj if (a, b) in cross)} of {len(hexadj)}")
    # Moser-rotation invariance: is it explained by shared witnesses?
    for s in (1, 2):
        sh = sum(1 for q in SP if OL.kof[q] <= 2 and set(wit[q]) & set(wit[LL.rho(SP, q, s)]))
        print(f"   rotation s={s}: circle points q (hexagon <= 2) sharing a witness with rho_s(q): {sh} of 42")
    # the forced-equal / forced-different structure among the 54 natural colours
    same = sum(1 for a, b in itertools.combinations(SP, 2) if np.all(nu[a] == nu[b]))
    diff = sum(1 for a, b in itertools.combinations(SP, 2) if np.all(nu[a] != nu[b]))
    print(f"pairs of circle points with nu ALWAYS equal: {same}; ALWAYS different: {diff}; of {54 * 53 // 2}")
    np.save(os.path.join(ROOT, "runs/mono/nu_table.npy"), np.array([nu[q] for q in SPs]))
    with open(os.path.join(ROOT, "runs/mono/nu_witnesses.txt"), "w") as f:
        for q in SPs:
            f.write(f"{OL.EA[q]:.1f} {OL.kof[q]} : {' '.join(map(str, wit[q]))}\n")


if __name__ == "__main__":
    main()
