"""
Local repair (large-neighbourhood search) towards a separating colouring of "open 4H4 + S" (S = a set of circle points).

Start from the verified separating colouring c of the open gadget whose largest addable set misses the fewest points of
S. Keep c FIXED everywhere except a free region: the interior neighbours of the missed circle points, grown by k hops in
the unit-distance graph of the open gadget. Then solve exactly (CaDiCaL, conflict budget) for colours of the free region
and of all points of S (each point of S must avoid the centre's colour, which stays fixed, as does (8/9,0)). k grows
until a repair is found or the free region gets too big. A repair gives a colouring of open 4H4 + S with the pair
separated, which is then re-checked on the COMPLETE unit-distance graph by tools/check_mono_colouring.py; only that check
counts. "No repair within k hops" proves nothing about S (the rest of the colouring was frozen).
Usage: python -I tools/lns_window.py OUTDIR NAME "a,b,c,..." [--kmax 12] [--maxfree 20000] [--budget 3000000] [--starts 3]
"""
import argparse, glob, os, subprocess, sys, time
from collections import deque
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("name"); ap.add_argument("spec")
    ap.add_argument("--kmax", type=int, default=12); ap.add_argument("--maxfree", type=int, default=20000)
    ap.add_argument("--budget", type=int, default=3000000); ap.add_argument("--starts", type=int, default=3)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    angs = [float(x) for x in a.spec.split(",")]
    S = sorted((c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs)), key=lambda c: PC.ANG[c])
    assert len(S) == len(angs)
    O, n = PC.O, len(PC.O)
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    fam = []
    for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt"))) + sorted(glob.glob(os.path.join(ROOT, "runs/mono/triples/*colouring*.txt"))):
        col = [int(x) for x in open(cf).read().split()][:n]
        if col[PC.Z0] == col[PC.Z1]:
            continue
        ch = PC.maxadd(col)[0]
        fam.append((sum(1 for s in S if s not in ch), os.path.basename(cf), col, ch))
    fam.sort(key=lambda f: f[0])
    print(f"{a.name}: {len(S)} circle points; {len(fam)} verified separating colourings; fewest missed points: "
          f"{[f[0] for f in fam[:8]]}", flush=True)
    for miss, src, col, ch in fam[:a.starts]:
        blocked = [s for s in S if s not in ch]; acol = col[PC.Z0]
        seed = sorted({j for s in blocked for j in PC.NB[s]} - {PC.Z0, PC.Z1})
        dist = {v: 0 for v in seed}; q = deque(seed)
        for k in range(a.kmax + 1):
            free = sorted(v for v, d in dist.items() if d <= k)
            if len(free) > a.maxfree:
                print(f"  start {src} (misses {miss}): free region {len(free)} > {a.maxfree} at k={k}; stop", flush=True); break
            fset = set(free); var = {}
            for v in free:
                var[v] = len(var)
            for s in S:
                var[s] = len(var)
            lit = lambda x, c: 4 * var[x] + c + 1
            F = []
            for v in free:
                F.append([lit(v, c) for c in range(4)])
                for u in adj[v]:
                    if u in fset:
                        if u > v:
                            F += [[-lit(v, c), -lit(u, c)] for c in range(4)]
                    else:
                        F.append([-lit(v, col[u])])
            for s in S:
                F.append([lit(s, c) for c in range(4) if c != acol]); F.append([-lit(s, acol)])
                for j in PC.NB[s]:
                    if j in fset:
                        F += [[-lit(s, c), -lit(j, c)] for c in range(4)]
                    else:
                        F.append([-lit(s, col[j])])
                for d in PC.CC[s]:
                    if d in var and var[d] > var[s]:
                        F += [[-lit(s, c), -lit(d, c)] for c in range(4)]
            with Solver(name="cadical195", bootstrap_with=F) as sv:
                sv.conf_budget(a.budget); r = sv.solve_limited(); model = sv.get_model() if r else None
            print(f"  start {src} (misses {miss}): k={k}: {len(free)} free interior points -> "
                  f"{'REPAIRED' if r else ('no repair' if r is False else 'budget exhausted')} ({time.time() - t0:.0f}s)", flush=True)
            if r:
                tr = {x for x in model if x > 0}
                new = list(col)
                for v in free:
                    new[v] = next(c for c in range(4) if lit(v, c) in tr)
                scol = [next(c for c in range(4) if lit(s, c) in tr) for s in S]
                pf, cf = os.path.join(a.out, a.name + "_points.txt"), os.path.join(a.out, a.name + "_colouring.txt")
                with open(pf, "w") as f:
                    f.write(f"# open 4H4 plus circle points at {a.spec} deg\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                    f.write("".join(" ".join(map(str, p)) + "\n" for p in O + S))
                open(cf, "w").write("".join(f"{x}\n" for x in new + scol))
                v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
                ok = "ALL CHECKS PASSED" in v
                print(f"RESULT: {a.name}: " + ("NOT forced (repaired colouring verified on the complete graph)" if ok
                      else "repaired colouring FAILED the complete-graph check") + f" ({time.time() - t0:.0f}s)", flush=True)
                return
            # grow one more hop
            for _ in range(len(q)):
                x = q.popleft()
                for y in adj[x]:
                    if y not in dist and y not in (PC.Z0, PC.Z1):
                        dist[y] = dist[x] + 1; q.append(y)
    print(f"RESULT: {a.name}: no local repair found (says nothing about forcing) ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
