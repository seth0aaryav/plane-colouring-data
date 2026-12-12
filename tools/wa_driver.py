"""
W_A driver (30 Nov 2026): keep the far-region CEGAR on the window W_A (27 circle points, 307.1..120.0 deg) going in
rounds until it is decided.
Each round: (1) pool every W_A refutation clause found so far (all runs/mono/far_ladder_*/WA_{blocking,preload}.cnf and
the driver's own rounds; duplicates removed; every one of them is an implied clause of the same formula - an UNSAT core
of open 4H4 + W_A, pair separated, colour 3 banned at w); (2) start K workers of tools/far_cores_fed2.py, each with a
different seed colouring (so a different far region and different phases), its own shard of the free symmetry-variant
pool, and the shared refill directory; (3) wait. A worker's FORCED (open-gadget solve UNSAT, or an empty core) is
re-proved at once by tools/far_certify.py with Kissat on exactly the clauses that worker used, and the driver stops; a
worker's SAT answer (a colouring of open 4H4 + W_A, checked on the complete graph by far_cores itself) would mean W_A does
NOT force the pair, and the driver stops too. A FORCED answer counts only once the second solver agrees.
Usage: python -I tools/wa_driver.py [--workers 7] [--round-minutes 30]
"""
import argparse, glob, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PY = sys.executable; D = os.path.join(ROOT, "runs/mono/wa_drive"); NEWCOLS = os.path.join(ROOT, "runs/mono/wa_newcols")
SPEC = open(os.path.join(ROOT, "runs/mono/far_ladder_WA_only.txt")).read().split()[1]
SEEDS = ["ext_31", "ext_27", "ext_33", "ext_0", "ext_16", "ext_13", "ext_24", "ext_11", "ext_5", "ext_23"]


def log(s, important=False):
    line = f"{time.strftime('%H:%M')} {s}"
    print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    if important:
        open(os.path.join(ROOT, "runs/PAUSED_FOR_4H4.txt"), "a").write("W_A driver: " + line + "\n")


def pool_clauses(out):
    files = sorted(glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_blocking.cnf")) +
                   glob.glob(os.path.join(ROOT, "runs/mono/far_ladder_*/WA_preload.cnf")) +
                   glob.glob(os.path.join(D, "r*/w*/WA_blocking.cnf")))
    seen = set(); n = 0
    with open(out, "w") as g:
        for f in files:
            for l in open(f):
                t = l.split()
                if not t or t[-1] != "0":
                    continue
                key = tuple(sorted(int(x) for x in t[:-1]))
                assert all(x < 0 for x in key), f"non-negative literal in {f}"
                if key in seen:
                    continue
                seen.add(key); g.write(" ".join(map(str, key)) + " 0\n"); n += 1
    return n, len(files)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=7); ap.add_argument("--round-minutes", type=float, default=30)
    a = ap.parse_args(); os.makedirs(D, exist_ok=True); os.makedirs(NEWCOLS, exist_ok=True)
    r = 1 + max([int(m.group(1)) for x in glob.glob(os.path.join(D, "r*")) for m in [re.search(r"/r(\d+)$", x)] if m] + [0])
    log(f"started: {a.workers} workers, {a.round_minutes} min rounds, from round {r}", important=True)
    while True:
        rd = os.path.join(D, f"r{r}"); os.makedirs(rd, exist_ok=True); pre = os.path.join(rd, "WA_preload.cnf")
        n, nf = pool_clauses(pre)
        log(f"round {r}: {n} distinct W_A clauses pooled from {nf} files; {len(glob.glob(os.path.join(NEWCOLS, '*.txt')))} refill colourings", important=True)
        procs = []
        for i in range(a.workers):
            wd = os.path.join(rd, f"w{i}"); os.makedirs(wd, exist_ok=True)
            cmd = [PY, "-I", os.path.join(HERE, "far_cores_fed2.py"), wd, "WA", SPEC, "--minutes", str(a.round_minutes),
                   "--seed-colouring", SEEDS[i % len(SEEDS)], "--minimize", "3000", "--hops", "auto", "--local",
                   "--preload", pre, "--pool-shard", f"{i}/{a.workers}", "--refill", NEWCOLS]
            procs.append((i, wd, subprocess.Popen(cmd, stdout=open(os.path.join(wd, "WA.log"), "w"), stderr=subprocess.STDOUT,
                                                  start_new_session=True)))
        decided = None
        while procs and not decided:
            time.sleep(20)
            for i, wd, p in list(procs):
                if p.poll() is None:
                    continue
                procs.remove((i, wd, p)); txt = open(os.path.join(wd, "WA.log"), errors="replace").read()
                res = (re.findall(r"RESULT: .*", txt) or ["RESULT: (none - worker crashed?)"])[-1]
                blocks = sum(1 for _ in open(os.path.join(wd, "WA_blocking.cnf"))) if os.path.exists(os.path.join(wd, "WA_blocking.cnf")) else 0
                log(f"round {r} worker {i}: {res[:150]} ({blocks} new clauses)")
                if "FORCED according" in res:
                    decided = ("FORCED", i, wd)
                elif "NOT forced" in res:
                    decided = ("NOT FORCED", i, wd)
                elif "FAILED" in res or "crashed" in res:
                    log(f"round {r} worker {i}: problem - {res[:150]}", important=True)
        if decided:
            kind, i, wd = decided
            if kind == "NOT FORCED":
                log(f"*** W_A is NOT forced: worker {i} of round {r} found a separating colouring of open 4H4 + W_A, verified on the "
                    f"complete graph by far_cores ({wd}) - stopping", important=True)
                return
            log(f"*** W_A FORCED according to CaDiCaL (worker {i}, round {r}); re-proving every clause and the final step with Kissat", important=True)
            open(os.path.join(ROOT, "runs/mono/far_ladder_WADRIVE.log"), "a").write(
                f"[{time.strftime('%H:%M:%S')}] STOP: WA is FORCED according to CaDiCaL (driver round {r} worker {i}) - confirm with Kissat\n")
            cert = subprocess.run([PY, "-I", os.path.join(HERE, "far_certify.py"), SPEC, pre, os.path.join(wd, "WA_blocking.cnf"), "--jobs", "4"],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
            open(os.path.join(rd, "far_certify.log"), "w").write(cert)
            log("far_certify: " + ((re.findall(r"RESULT: .*", cert) or ["no RESULT line"])[-1])[:200], important=True)
            return
        r += 1


if __name__ == "__main__":
    main()
