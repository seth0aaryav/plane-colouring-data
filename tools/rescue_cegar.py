"""
Rescue for guided searches (tools/cegar_disk.py) that were started before the fix of 27 Nov 2026.

Those runs, with --score triangles, crash right after the solver says "NOT 4-colourable" (a name clash),
before they write points.txt and the RESULT line. Nothing is lost: checkpoint_points.txt, written at the end
of every round, holds exactly the points of the final (unsatisfiable) solve.

This watcher finds such logs, rebuilds the graph from the checkpoint with exact unit distances, peels points
with at most 3 neighbours (they can always be coloured last, so this keeps the graph 5-chromatic), saves
points.txt in the run folder and appends the RESULT line. tools/auto_disk.py then re-proves it from scratch
with two solvers, exactly as for any other run. The rescue itself proves nothing; it only hands the graph on.

Runs started before checkpoints existed have no checkpoint; for them the watcher replays the run's saved command
(runs/<run>.cmd) with the fixed code, which is deterministic and so reaches the same graph and saves it.

Usage: python -I tools/rescue_cegar.py [--hours 72] [--once]
"""
import argparse, glob, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import udg


def rescue(log):
    text = open(log).read()
    if "RESULT:" in text or "solver: NOT 4-colourable" not in text:
        return False
    tail = text.split("solver: NOT 4-colourable", 1)[1]
    if "Traceback" not in tail:             # the run may still be peeling and about to write its own result
        return False
    run = log[:-4]
    ck = os.path.join(run, "checkpoint_points.txt")
    m = re.search(r"NOT 4-colourable with (\d+) points", text)
    rad = re.search(r"radius ([\d.]+), centre", text)
    if not os.path.exists(ck) and m and os.path.exists(run + ".cmd"):
        # runs started before checkpoints existed: the search is deterministic (Kissat with a fixed formula
        # gives the same colouring, and the ranking has no randomness), so re-running the same command with the
        # fixed code walks the same path and reaches the same graph - this time saving it. Checked on
        # densify_k_g5713_r097: the replay matched the original round for round.
        args = open(run + ".cmd").read().split()
        args[0] = run + "_replay"
        if "--hours" in args:
            args[args.index("--hours") + 1] = "200"
        rlog = run + "_replay.log"
        if not os.path.exists(rlog):
            import subprocess
            subprocess.Popen(["nice", "-n", "5", os.path.join(ROOT, "..", ".venv", "bin", "python"), "-I", "tools/cegar_disk.py"] + args,
                             stdout=open(rlog, "w"), stderr=subprocess.STDOUT, cwd=ROOT, start_new_session=True)
            with open(log, "a") as f:
                f.write(f"[{time.strftime('%H:%M:%S')} rescue] no checkpoint: replaying the same command with the fixed code -> {rlog} "
                        f"(expected to end NOT 4-colourable with {m.group(1)} points)\n")
            print(f"{time.strftime('%H:%M')} {log}: success without checkpoint -> REPLAY started ({rlog}); "
                  f"it should end with {m.group(1)} points", flush=True)
        return True
    if not (os.path.exists(ck) and m and rad):
        print(f"{log}: crashed after success but no checkpoint/size/radius found - check by hand", flush=True)
        return True
    A = udg.load_points(ck)
    if len(A) != int(m.group(1)):
        print(f"{log}: checkpoint has {len(A)} points, the solver said {m.group(1)} - NOT rescued, check by hand", flush=True)
        return True
    adj = udg.adjacency(len(A), udg.unit_edges(A))
    alive = set(range(len(A))); d = [len(s) for s in adj]
    stack = [v for v in alive if d[v] <= 3]
    while stack:
        v = stack.pop()
        if v not in alive:
            continue
        alive.discard(v)
        for w in adj[v]:
            if w in alive:
                d[w] -= 1
                if d[w] == 3:
                    stack.append(w)
    keep = sorted(alive)
    udg.save_points(os.path.join(run, "points.txt"), A[keep])
    with open(log, "a") as f:
        f.write(f"[{time.strftime('%H:%M:%S')} rescue] rebuilt from checkpoint_points.txt ({len(A)} points, exact edges, peeled)\n")
        f.write(f"[{time.strftime('%H:%M:%S')} rescue] RESULT: radius {rad.group(1)}: {len(keep)} points -> NOT 4-colourable (5-chromatic!) (rescued)\n")
    print(f"{time.strftime('%H:%M')} {log}: RESCUED, {len(keep)} points handed to auto_disk for exact proof", flush=True)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hours", type=float, default=72); ap.add_argument("--once", action="store_true")
    a = ap.parse_args(); os.chdir(ROOT); end = time.time() + a.hours * 3600; done = set()
    print(f"{time.strftime('%H:%M')} watching runs/densify_*.log for searches that crashed after success", flush=True)
    while True:
        for log in sorted(glob.glob("runs/densify_*.log")):
            if log not in done and rescue(log):
                done.add(log)
        if a.once or time.time() > end:
            break
        time.sleep(60)


if __name__ == "__main__":
    main()
