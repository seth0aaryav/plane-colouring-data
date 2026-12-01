"""
Local search (TabuCol, tools/tabucol) for a separating 4-colouring of open 4H4 + a set of circle points.

The pair is forced apart by a virtual edge between (0,0) and (8/9,0). The search starts from the verified colouring
(of the open gadget) whose largest addable set misses the fewest points of S, with the points of S given their free
colour where they have one. Tabu search can only FIND colourings: anything it returns is checked exactly by
tools/check_mono_colouring.py on the complete unit-distance graph (without the virtual edge) before it is reported.
Usage: python -I tools/arc_tabu.py OUTDIR "a,b,c,..." [...] [--iters 30000000] [--seeds 3]
"""
import argparse, glob, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("sets", nargs="+")
    ap.add_argument("--iters", type=int, default=30000000); ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--min-miss", type=int, default=0)   # calibration: only use starts missing >= this many points of S
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    fam = []
    for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt"))):
        col = [int(x) for x in open(cf).read().split()][:len(PC.O)]
        fam.append((col, PC.maxadd(col)[0]))
    O, n = PC.O, len(PC.O)
    for spec in a.sets:
        angs = [float(x) for x in spec.split(",")]
        S = sorted((c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs)), key=lambda c: PC.ANG[c])
        assert len(S) == len(angs)
        idx = {c: n + t for t, c in enumerate(S)}; m = n + len(S)
        E = list(PC.EDGES)
        for c in S:
            E += [(j, idx[c]) for j in PC.NB[c]] + [(idx[c], idx[d]) for d in PC.CC[c] if d in idx and idx[d] > idx[c]]
        Ev = E + [(PC.Z0, PC.Z1)]                                    # virtual edge: the pair must differ
        cands = [f for f in fam if sum(1 for c in S if c not in f[1]) >= a.min_miss]
        col0, chosen = min(cands, key=lambda f: sum(1 for c in S if c not in f[1]))
        start = col0 + [chosen.get(c, -1) for c in S]
        miss = sum(1 for c in S if c not in chosen)
        name = "t_" + "_".join(f"{x:.1f}" for x in angs)[:80]
        verdict = f"no colouring found (start misses {miss} points)"
        for seed in range(1, a.seeds + 1):
            inp = f"{m} {len(Ev)} 4 {a.iters} {seed}\n" + "".join(f"{u} {v}\n" for u, v in Ev) + " ".join(map(str, start)) + "\n"
            r = subprocess.run([os.path.join(HERE, "tabucol")], input=inp, stdout=subprocess.PIPE, text=True).stdout.split()
            if r and r[0] == "OK":
                col = [int(x) for x in r[1:1 + m]]
                pf, cf = os.path.join(a.out, name + "_points.txt"), os.path.join(a.out, name + "_colouring.txt")
                with open(pf, "w") as f:
                    f.write(f"# open 4H4 plus circle points at {spec}\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
                    f.write("".join(" ".join(map(str, p)) + "\n" for p in O + S))
                open(cf, "w").write("".join(f"{x}\n" for x in col))
                v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
                verdict = ("NOT forced (tabu colouring verified on the complete graph)" if "ALL CHECKS PASSED" in v
                           else "tabu colouring FAILED the check")
                break
            elif r:
                best = [int(x) for x in r[2:2 + m]]
                real = sum(1 for u, v in E if best[u] == best[v])
                same = ", pair same colour" if best[PC.Z0] == best[PC.Z1] else ""
                verdict = f"no colouring found; best {r[1]} conflicts ({real} on real edges{same}; start misses {miss} points)"
        print(f"{spec[:60]}...: {verdict} ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
