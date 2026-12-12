"""
(far_ladder_fed: identical to tools/far_ladder.py except that each target runs tools/far_cores_fed.py - the CEGAR that
tries the free symmetry-variant pool first; head-to-head on W_A (30 Nov 2026): 37 vs 0 new refutations in 15 min.)
Climb through a list of circle-point sets with tools/far_cores.py, always seeding from the verified colouring that misses
the fewest points of the target. Every new separating colouring is turned into its largest extension (all circle points
it can take, exactly, hexagon by hexagon) and re-checked on the COMPLETE unit-distance graph by
tools/check_mono_colouring.py; only then is it added to the family (runs/mono/hitting_all/ext_fcK_*), where it may already
settle later targets (a set inside a verified extension is not forced). Targets are taken greedily: fewest missed points
first. A "FORCED" from far_cores is a single-solver answer: the climb stops and reports it for independent confirmation.
Usage: python -I tools/far_ladder.py TARGETS.txt OUTDIR [--minutes 40]      (TARGETS: lines "name a,b,c,...")
"""
import argparse, glob, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC


def log(s):
    print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)


def spec_set(spec):
    angs = [float(x) for x in spec.split(",")]
    S = {c for c in PC.SPOKES if any(abs(((PC.ANG[c] - t + 180) % 360) - 180) < 0.05 for t in angs)}
    assert len(S) == len(angs), spec
    return S


# every target name used by the climbs or the far_cores runs, with its circle points (for clause inheritance)
KNOWN = {"arc7_0": "0.0,7.1,9.7,16.8,343.2,350.3,352.9", "arc7_0m": "0.0,7.1,9.7,16.8,343.2,350.3,352.9",
         "arc7_0v2": "0.0,7.1,9.7,16.8,343.2,350.3,352.9", "ctrl5": "350.3,352.9,0.0,7.1,9.7", "ctrl5w": "350.3,352.9,0.0,7.1,9.7"}
for _f in glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*.txt")):
    for _l in open(_f):
        if _l.strip() and len(_l.split()) == 2:
            KNOWN.setdefault(_l.split()[0], _l.split()[1])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("targets"); ap.add_argument("out"); ap.add_argument("--minutes", type=float, default=40); ap.add_argument("--tag", default=""); ap.add_argument("--locks", default="runs/mono/far_ladder_locks")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); n = len(PC.O)
    T = [(l.split()[0], l.split()[1]) for l in open(a.targets) if l.strip()]
    fam = {}
    def reload():
        # the family is re-read from disk before every choice, so parallel climbs share their colourings; an ext_fc*
        # file counts only once its "<file>.ok" marker exists (written after its complete-graph check passed)
        for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt"))):
            if cf in fam or ("/ext_fc" in cf and not os.path.exists(cf + ".ok")):
                continue
            fam[cf] = set(PC.maxadd([int(x) for x in open(cf).read().split()][:n])[0])
            P = [tuple(map(int, l.split())) for l in open(cf.replace("_colouring", "_points")) if l.strip() and not l.startswith("#")]
            filed[cf] = set(P[n:])                     # the circle points the complete-graph check actually covered
    filed = {}
    reload()
    locks = os.path.join(ROOT, a.locks); os.makedirs(locks, exist_ok=True)      # a new pass uses a new lock folder
    log(f"{len(T)} targets, {len(fam)} verified colourings in the family")
    todo = dict(T); undecided = []
    while todo:
        reload(); best = {}
        for name, spec in todo.items():
            S = spec_set(spec); cf, A = min(fam.items(), key=lambda kv: len(S - kv[1])); best[name] = (len(S - A), cf)
        for name in list(todo):
            S = spec_set(todo[name]); hit = next((cf for cf, A in filed.items() if S <= A), None)
            if hit:
                log(f"RESOLVED {name}: NOT forced - inside the verified extension {os.path.basename(hit)}"); todo.pop(name); best.pop(name)
        if not todo:
            break
        name = min(todo, key=lambda k: best[k][0]); miss, seed = best[name]; spec = todo.pop(name)
        try:                                   # claim the target (atomic); another climb may already have it
            os.close(os.open(os.path.join(locks, name), os.O_CREAT | os.O_EXCL | os.O_WRONLY))
        except FileExistsError:
            log(f"skip {name}: claimed by another climb"); continue
        # implied clauses learned on the SAME target or on any SUBSET of it: a separating colouring of open 4H4 + S
        # restricts to one of open 4H4 + T for every T inside S, so a far pattern refuted for T is refuted for S too
        # (the clauses only mention interior points, numbered the same in every formula)
        S_now = spec_set(spec); own, inh = [], []
        for f in glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/*_blocking.cnf")) + glob.glob(os.path.join(ROOT, "runs/mono/farcores/*_blocking.cnf")):
            if not os.path.getsize(f) or f.startswith(os.path.join(ROOT, a.out) + os.sep):
                continue
            tname = os.path.basename(f)[:-len("_blocking.cnf")]; tspec = KNOWN.get(tname)
            if tspec is None:
                continue
            (own if tname == name else inh if spec_set(tspec) <= S_now else []).append(f)
        pre = []; prev = own + inh
        if prev:
            pf = os.path.join(a.out, name + "_preload.cnf"); kept = 0
            with open(pf, "w") as g:
                for f in own:
                    g.write(open(f).read())
                cl = sorted((l for f in inh for l in open(f) if l.strip()), key=lambda l: len(l.split()))[:5000]
                g.write("".join(cl)); kept = len(cl)
            pre = ["--preload", pf]
        log(f"far_cores on {name} ({len(spec_set(spec))} points; best seed {os.path.basename(seed)} misses {miss}) for {a.minutes} min"
            + (f"; reusing {sum(1 for f in own for l in open(f) if l.strip())} implied clauses of earlier runs on it and {kept} inherited from "
               f"{len(inh)} run(s) on subsets" if prev else ""))
        r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "far_cores_fed.py"), a.out, name, spec, "--minutes", str(a.minutes),
                            "--seed-colouring", seed, "--minimize", "3000", "--hops", "auto", "--local"] + pre, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        open(os.path.join(a.out, name + ".log"), "w").write(r)
        res = (re.findall(r"RESULT: .*", r) or ["RESULT: (none - far_cores crashed?)"])[-1]
        log(f"  {res}")
        if "FORCED according" in res:
            log(f"STOP: {name} is FORCED according to CaDiCaL - confirm with Kissat before anything else"); return
        if "NOT forced" not in res:
            undecided.append(name); continue
        col = [int(x) for x in open(os.path.join(a.out, name + "_colouring.txt")).read().split()][:n]
        ch = PC.maxadd(col)[0]; A = sorted(ch, key=lambda c: PC.ANG[c])
        k = 1 + max([int(m.group(1)) for f in glob.glob(os.path.join(ROOT, f"runs/mono/hitting_all/ext_fc{a.tag}*_colouring.txt"))
                     for m in [re.search(rf"ext_fc{a.tag}(\d+)_", f)] if m] + [0])
        pf = os.path.join(ROOT, f"runs/mono/hitting_all/ext_fc{a.tag}{k}_points.txt"); cf = pf.replace("_points", "_colouring")
        with open(pf, "w") as f:
            f.write(f"# open 4H4 plus the {len(A)} circle points addable to the far_cores colouring for {name}\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + A))
        open(cf, "w").write("".join(f"{x}\n" for x in col + [ch[c] for c in A]))
        v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pf, cf, "--pair"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        if "ALL CHECKS PASSED" in v:
            fam[cf] = set(ch); open(cf + ".ok", "w").write(v[-400:])
            log(f"  new verified extension ext_fc{a.tag}{k}: {len(A)} circle points ({', '.join(f'{PC.ANG[c]:.1f}' for c in A)})")
        else:
            log(f"  WARNING: extension ext_fc{a.tag}{k} FAILED the complete-graph check; not added")
    log(f"done; undecided: {undecided or 'none'}")


if __name__ == "__main__":
    main()
