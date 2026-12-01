"""
Cardinality descent towards a circle set S (idea 55): ask for a separating colouring of open 4H4 in which AT MOST k points
of S are blocked (a circle point is blocked when its interior neighbours use all three colours other than the centre's),
starting from the best verified colouring (k = its number of blocked points of S, minus one) and lowering k after each
success. Any k works with any subset, so this is far looser than demanding one particular set of points.
Encoding: (0,0) = colour 0, (8/9,0) = colour 1, colour 3 banned at one neighbour w of (8/9,0) (sound: the 2<->3 swap
preserves blocked/unblocked); u(p,c) <- some interior neighbour of p has colour c; b(p) <- u(p,1) & u(p,2) & u(p,3);
sum of b(p) over S <= k (sequential counter). The solver can only find colourings; each is extended to every circle point
it can take (exactly, hexagon by hexagon) and re-checked on the COMPLETE graph by tools/check_mono_colouring.py; only a
passing extension gets its ".ok" marker and joins the family.
Usage: python -I tools/card_descent.py NAME "a,b,c,..." [--minutes 12] [--seed ext_33]
"""
import argparse, glob, os, subprocess, sys, threading, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("name"); ap.add_argument("spec")
    ap.add_argument("--minutes", type=float, default=12); ap.add_argument("--seed", default=None)
    a = ap.parse_args(); t0 = time.time(); n = len(PC.O); log = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    angs = [float(x) for x in a.spec.split(",")]
    S = [c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs)]
    assert len(S) == len(angs)
    lit = lambda v, c: 4 * v + c + 1
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    F = [[lit(v, c) for c in range(4)] for v in range(n)] + [[-lit(u, c), -lit(v, c)] for u, v in PC.EDGES for c in range(4)]
    F += [[lit(PC.Z0, 0)], [lit(PC.Z1, 1)]]
    w = adj[PC.Z1][0]; F.append([-lit(w, 3)])
    top = 4 * n; U = {}; B = {}
    for p in S:
        for c in (1, 2, 3):
            top += 1; U[p, c] = top
            F += [[-lit(j, c), top] for j in PC.NB[p] if j != PC.Z0]
        top += 1; B[p] = top
        F.append([top, -U[p, 1], -U[p, 2], -U[p, 3]])
    # family: verified colourings and how many points of S each blocks
    fam = []
    for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt"))):
        if "/ext_fc" in cf and not os.path.exists(cf + ".ok"):
            continue
        col = [int(x) for x in open(cf).read().split()][:n]
        ch = PC.maxadd(col)[0]; fam.append((sum(1 for p in S if p not in ch), cf, col))
    fam.sort()
    k0, cf, col = fam[0] if a.seed is None else next(f for f in fam if os.path.basename(f[1]).startswith(a.seed + "_"))
    log(f"{a.name}: {len(S)} circle points; best verified colouring {os.path.basename(cf)} blocks {k0} of them")
    a0, b0 = col[PC.Z0], col[PC.Z1]; rest = [x for x in range(4) if x not in (a0, b0)]
    if col[w] == rest[1]:
        rest = rest[::-1]
    perm = {a0: 0, b0: 1, rest[0]: 2, rest[1]: 3}
    phases = [lit(v, perm[col[v]]) for v in range(n)]
    k = k0 - 1; found = 0
    while k >= 0 and time.time() - t0 < 60 * a.minutes:
        card = CardEnc.atmost(lits=[B[p] for p in S], bound=k, top_id=top, encoding=EncType.seqcounter)
        with Solver(name="cadical195", bootstrap_with=F + card.clauses) as s:
            s.set_phases(phases)
            # PySAT's CaDiCaL ignores interrupt(), so solve in slices of 50,000 conflicts (the search state carries over)
            # and check the clock between slices
            r = None
            while r is None and time.time() - t0 < 60 * a.minutes:
                s.conf_budget(50000); r = s.solve_limited()
            m = s.get_model() if r else None
        if not r:
            log(f"  at most {k} blocked: {'UNSAT - no colouring blocks fewer than ' + str(k + 1) if r is False else 'no answer in the budget'} "
                f"({time.time() - t0:.0f}s)")
            break
        tr = {x for x in m if 0 < x <= 4 * n}; newcol = [next(c for c in range(4) if lit(v, c) in tr) for v in range(n)]
        ch = PC.maxadd(newcol)[0]; A = sorted(ch, key=lambda c: PC.ANG[c]); miss = [p for p in S if p not in ch]
        if len(miss) > k:
            log(f"  ENCODING MISMATCH: the solver promised at most {k} blocked, maxadd finds {len(miss)} - stop"); break
        found += 1; tag = f"fccd{a.name}{found}"
        pf = os.path.join(ROOT, f"runs/mono/hitting_all/ext_{tag}_points.txt"); cfo = pf.replace("_points", "_colouring")
        if os.path.exists(cfo):
            log("  output exists already; stop"); break
        with open(pf, "w") as f:
            f.write(f"# open 4H4 plus the {len(A)} circle points addable to a card_descent colouring for {a.name}\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + A))
        open(cfo, "w").write("".join(f"{x}\n" for x in newcol + [ch[c] for c in A]))
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cfo, "--pair"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        ok = "ALL CHECKS PASSED" in v
        if ok:
            open(cfo + ".ok", "w").write(v[-400:])
        log(f"  at most {k} blocked: FOUND a colouring blocking {len(miss)} of the {len(S)} points "
            f"({', '.join(f'{PC.ANG[p]:.1f}' for p in sorted(miss, key=lambda p: PC.ANG[p]))}); extension ext_{tag} "
            f"({len(A)} circle points) {'VERIFIED on the complete graph' if ok else 'FAILED the check'} ({time.time() - t0:.0f}s)")
        if not miss and ok:
            log(f"RESULT: {a.name}: NOT forced (extension ext_{tag} verified on the complete graph)"); return
        phases = [lit(v, newcol[v]) for v in range(n)]; k = len(miss) - 1
    log(f"RESULT: {a.name}: descent stopped ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
