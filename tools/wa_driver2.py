"""
W_A driver 2 (30 Nov 15:35): as tools/wa_driver.py, but the workers are tools/far_cores_fed3.py with LIVE clause sharing
inside each round (--share over this round's worker files), 45-minute rounds by default, and at start-up it first checks
the worker logs of earlier rounds for a FORCED / NOT forced result that no driver has handled yet.
30 Nov 16:15: a FORCED answer is certified on the round preload + ALL of that round's worker files (live sharing means
the FORCED worker also used other workers' clauses), also when the FORCED answer is found at start-up.
30 Nov 16:25: per-round worker settings from runs/mono/wa_drive/next_round.json (written by tools/wa_autopilot.py),
validated, with the old defaults as fallback; each round's settings are saved in rN/plan.json.
Original description:
W_A driver (30 Nov 14:45): keep the far-region CEGAR on the window W_A (27 circle points, 307.1..120.0 deg) going in
rounds until it is decided.
Each round: (1) pool every W_A refutation clause found so far (all runs/mono/far_ladder_*/WA_{blocking,preload}.cnf and
the driver's own rounds; duplicates removed; every one of them is an implied clause of the same formula - an UNSAT core
of open 4H4 + W_A, pair separated, colour 3 banned at w); (2) start K workers of tools/far_cores_fed2.py, each with a
different seed colouring (so a different far region and different phases), its own shard of the free symmetry-variant
pool, and the shared refill directory; (3) wait. A worker's FORCED (open-gadget solve UNSAT, or an empty core) is
re-proved at once by tools/far_certify.py with Kissat on exactly the clauses that worker used, and the driver stops; a
worker's SAT answer (a colouring of open 4H4 + W_A, checked on the complete graph by far_cores itself) would mean W_A does
NOT force the pair, and the driver stops too. Nothing here is claimed before the second solver agrees.
Usage: python -I tools/wa_driver.py [--workers 7] [--round-minutes 30]
"""
import argparse, glob, json, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PY = sys.executable; D = os.path.join(ROOT, "runs/mono/wa_drive"); NEWCOLS = os.path.join(ROOT, "runs/mono/wa_newcols")
SPEC = open(os.path.join(ROOT, "runs/mono/far_ladder_WA_only.txt")).read().split()[1]
GRACE = 180                      # seconds after a round's planned end before stragglers are left running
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


def snapshot_blocks(rd, out):
    """every COMPLETE clause line of this round's worker files (others may still be appending), duplicates removed"""
    seen = set()
    with open(out, "w") as g:
        for f in sorted(glob.glob(os.path.join(rd, "w*", "WA_blocking.cnf"))):
            data = open(f, errors="replace").read()
            for l in data[:data.rfind("\n") + 1].split("\n"):
                t = l.split()
                if not t or t[-1] != "0":
                    continue
                key = tuple(sorted(int(x) for x in t[:-1]))
                if key not in seen:
                    seen.add(key); g.write(" ".join(map(str, key + (0,))) + "\n")
    return len(seen)


def certify_round(rd, r, i):
    """FORCED by a sharing worker: it may have used clauses received from ANY worker of its round, so the second solver
    re-proves the round preload + every clause of every worker file of that round (a superset - each one is re-proved)"""
    log(f"*** W_A FORCED according to CaDiCaL (worker {i}, round {r}); re-proving every clause and the final step with Kissat", important=True)
    open(os.path.join(ROOT, "runs/mono/far_ladder_WADRIVE.log"), "a").write(
        f"[{time.strftime('%H:%M:%S')}] STOP: WA is FORCED according to CaDiCaL (driver round {r} worker {i}) - confirm with Kissat\n")
    allb = os.path.join(rd, "WA_round_blocking_snapshot.cnf"); n = snapshot_blocks(rd, allb)
    log(f"certifying with {os.path.join(rd, 'WA_preload.cnf')} + {n} distinct clauses from all round-{r} worker files", important=True)
    cert = subprocess.run([PY, "-I", os.path.join(HERE, "far_certify.py"), SPEC, os.path.join(rd, "WA_preload.cnf"), allb, "--jobs", "4"],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    open(os.path.join(rd, "far_certify.log"), "w").write(cert)
    log("far_certify: " + ((re.findall(r"RESULT: .*", cert) or ["no RESULT line"])[-1])[:200], important=True)


SEEDDIR = os.path.join(ROOT, "runs/mono/hitting_all")


def round_plan(a):
    """settings for the next round. tools/wa_autopilot.py may write runs/mono/wa_drive/next_round.json =
    {"workers": k, "minutes": m, "per_worker": [{"seed": "ext_5", "minimize": 3000, "reverse": false}, ...]}.
    Anything missing or invalid falls back to the defaults (SEEDS[i], --minimize 3000, forward pool, --round-minutes),
    so a bad file can never stop a round. Only the search strategy changes - never the formula or the clauses."""
    try:
        cfg = json.load(open(os.path.join(D, "next_round.json")))
        cfg = cfg if isinstance(cfg, dict) else {}
    except Exception:
        cfg = {}
    ok_int = lambda x, lo, hi: isinstance(x, int) and not isinstance(x, bool) and lo <= x <= hi
    nw = cfg["workers"] if ok_int(cfg.get("workers"), 1, 11) else a.workers
    mins = cfg.get("minutes")
    mins = mins if isinstance(mins, (int, float)) and not isinstance(mins, bool) and 10 <= mins <= 180 else a.round_minutes
    per = cfg.get("per_worker") if isinstance(cfg.get("per_worker"), list) else []
    plan = []
    for i in range(nw):
        o = per[i] if i < len(per) and isinstance(per[i], dict) else {}
        sd = o.get("seed")
        if not (isinstance(sd, str) and re.fullmatch(r"ext_\d+", sd) and os.path.exists(os.path.join(SEEDDIR, sd + "_colouring.txt"))):
            sd = SEEDS[i % len(SEEDS)]
        plan.append(dict(seed=sd, minimize=o["minimize"] if ok_int(o.get("minimize"), 0, 50000) else 3000, reverse=o.get("reverse") is True))
    return plan, mins


def worker_cmd(wd, rd, pre, i, nw, p, minutes):
    return ([PY, "-I", os.path.join(HERE, "far_cores_fed3.py"), wd, "WA", SPEC, "--minutes", str(minutes),
             "--seed-colouring", p["seed"], "--minimize", str(p["minimize"]), "--hops", "auto", "--local",
             "--preload", pre, "--pool-shard", f"{i}/{nw}", "--refill", NEWCOLS, "--share", os.path.join(rd, "w*", "WA_blocking.cnf")]
            + (["--reverse-pool"] if p["reverse"] else []))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=7); ap.add_argument("--round-minutes", type=float, default=45)
    a = ap.parse_args(); os.makedirs(D, exist_ok=True); os.makedirs(NEWCOLS, exist_ok=True)
    r = 1 + max([int(m.group(1)) for x in glob.glob(os.path.join(D, "r*")) for m in [re.search(r"/r(\d+)$", x)] if m] + [0])
    log(f"started: {a.workers} workers, {a.round_minutes} min rounds, from round {r}", important=True)
    for wlog in sorted(glob.glob(os.path.join(D, "r*/w*/WA.log"))):          # results no driver has handled yet
        res = (re.findall(r"RESULT: .*", open(wlog, errors="replace").read()) or [""])[-1]
        if "FORCED according" in res or "NOT forced" in res:
            log(f"*** earlier worker {wlog}: {res[:160]} - handle this first (driver stops)", important=True)
            if "FORCED according" in res:
                wd = os.path.dirname(wlog); certify_round(os.path.dirname(wd), re.search(r"/r(\d+)/", wlog).group(1), os.path.basename(wd))
            return
    # 17:50: a driver started while the previous round still runs waits for that round's planned end (+ 60 s)
    if r > 1:
        try:
            pj = json.load(open(os.path.join(D, f"r{r - 1}", "plan.json")))
            end = time.mktime(time.strptime(pj["started"], "%Y-%m-%d %H:%M:%S")) + 60 * float(pj["minutes"]) + 60
            if end > time.time():
                log(f"waiting for round {r - 1} to reach its planned end ({time.strftime('%H:%M:%S', time.localtime(end))}) before round {r}", important=True)
                time.sleep(end - time.time())
        except Exception:
            pass
    strays = []                                  # (round, round dir, worker, worker dir, process) left running past their round
    while True:
        rd = os.path.join(D, f"r{r}"); os.makedirs(rd, exist_ok=True); pre = os.path.join(rd, "WA_preload.cnf")
        n, nf = pool_clauses(pre)
        log(f"round {r}: {n} distinct W_A clauses pooled from {nf} files; {len(glob.glob(os.path.join(NEWCOLS, '*.txt')))} refill colourings", important=True)
        plan, rm = round_plan(a)
        json.dump(dict(round=r, minutes=rm, started=time.strftime("%Y-%m-%d %H:%M:%S"), workers=plan), open(os.path.join(rd, "plan.json"), "w"))
        log(f"round {r} plan ({rm} min): " + ", ".join(f"w{i} {p['seed']}/m{p['minimize']}{'/rev' if p['reverse'] else ''}" for i, p in enumerate(plan)))
        procs = []
        for i, p in enumerate(plan):
            wd = os.path.join(rd, f"w{i}"); os.makedirs(wd, exist_ok=True)
            cmd = worker_cmd(wd, rd, pre, i, len(plan), p, rm)
            procs.append((i, wd, subprocess.Popen(cmd, stdout=open(os.path.join(wd, "WA.log"), "w"), stderr=subprocess.STDOUT,
                                                  start_new_session=True)))
        decided = None
        # 17:50: a worker only checks its time limit between solves, so one long solve could hold the round for hours.
        # GRACE seconds after the planned end the round is over: workers still running are left running as stragglers
        # (their clauses and cube closures still count, their results are still logged and acted on).
        deadline = time.time() + 60 * float(rm) + GRACE
        while (procs or strays) and not decided:
            time.sleep(20)
            for rr, rrd, i, wd, p in [(r, rd, i, wd, p) for i, wd, p in procs] + list(strays):
                if p.poll() is None:
                    continue
                if (i, wd, p) in procs:
                    procs.remove((i, wd, p))
                else:
                    strays.remove((rr, rrd, i, wd, p))
                txt = open(os.path.join(wd, "WA.log"), errors="replace").read()
                res = (re.findall(r"RESULT: .*", txt) or ["RESULT: (none - worker crashed?)"])[-1]
                blocks = sum(1 for _ in open(os.path.join(wd, "WA_blocking.cnf"))) if os.path.exists(os.path.join(wd, "WA_blocking.cnf")) else 0
                log(f"round {rr} worker {i}: {res[:150]} ({blocks} new clauses)")
                if "FORCED according" in res:
                    decided = ("FORCED", rr, rrd, i, wd)
                elif "NOT forced" in res:
                    decided = ("NOT FORCED", rr, rrd, i, wd)
                elif "FAILED" in res or "crashed" in res:
                    log(f"round {rr} worker {i}: problem - {res[:150]}", important=True)
            if procs and time.time() > deadline and not decided:
                log(f"round {r}: {len(procs)} worker(s) still inside a long solve {GRACE} s after the round's end - left running "
                    f"(w{', w'.join(str(i) for i, wd, p in procs)}); next round starts", important=True)
                strays += [(r, rd, i, wd, p) for i, wd, p in procs]; procs = []
            if not procs:
                break                                    # this round is over; stragglers are polled in the next round
        if decided:
            kind, rr, rrd, i, wd = decided
            if kind == "NOT FORCED":
                log(f"*** W_A is NOT forced: worker {i} of round {rr} found a separating colouring of open 4H4 + W_A, verified on the "
                    f"complete graph by far_cores ({wd}) - stopping", important=True)
                return
            certify_round(rrd, rr, i)
            return
        r += 1


if __name__ == "__main__":
    main()
