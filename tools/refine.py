"""
Repeated refinement: make a found graph smaller again and again.

A solver that has proved "not 4-colourable" once keeps re-using that same proof, so asking it
again gives the same graph back. A FRESH solver has to find a new proof, and a new proof
usually needs fewer points. So each round here starts a fresh solver (tools/shrink.py) from
the smallest point set found so far by ANY search on this graph, and keeps what it proves.
When two rounds in a row bring nothing, the last round goes on to test points one at a time.

Only sets proven not 4-colourable are ever saved (by shrink.py); certify.py re-checks them.

Usage:
  python -I tools/refine.py g8168 [--rounds 20] [--first-seed 100]
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PY = sys.executable


def count(path):
    try:
        return sum(1 for line in open(path) if line.strip())
    except OSError:
        return 0


def smallest(name):
    """(points, path) of the smallest saved vertex list for this graph, or None."""
    best = None
    for pattern in (f"{name}_seed*", f"{name}_resume*"):
        for p in glob.glob(os.path.join(ROOT, "runs", pattern, "best_vertices.txt")):
            k = count(p)
            if k and (best is None or k < best[0]):
                best = (k, p)
    return best


def stable_copy(src, dst):
    """Copy a file another program may be rewriting: retry until two reads agree."""
    for _ in range(20):
        a = open(src).read()
        time.sleep(1)
        if a == open(src).read() and a.endswith("\n"):
            with open(dst, "w") as f:
                f.write(a)
            return
    shutil.copyfile(src, dst)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--rounds", type=int, default=20)
    ap.add_argument("--first-seed", type=int, default=100)
    args = ap.parse_args()
    graph = f"data/shukla_2611.06269/anc/{args.name}.txt"
    say = lambda msg: print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)

    while smallest(args.name) is None:          # wait for the first result on this graph
        time.sleep(120)

    stuck = 0
    for i in range(1, args.rounds + 1):
        before = smallest(args.name)
        out = f"runs/{args.name}_resume_r{i}"
        if os.path.exists(os.path.join(ROOT, out)):
            continue
        start = os.path.join(ROOT, "runs", f"{args.name}_refine_start_{i}.txt")
        stable_copy(before[1], start)
        last = stuck >= 2
        say(f"round {i}: fresh solver from {before[0]} points ({os.path.relpath(before[1], ROOT)})"
            + ("; then one point at a time" if last else ""))
        with open(os.path.join(ROOT, out + ".log"), "w") as log:
            subprocess.run([PY, "-I", "tools/shrink.py", graph, out, "--start", os.path.relpath(start, ROOT),
                            "--seed", str(args.first_seed + i)] + ([] if last else ["--phase-b-minutes", "0"]),
                           cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
        after = smallest(args.name)
        say(f"round {i}: smallest is now {after[0]} points")
        stuck = 0 if after[0] < before[0] else stuck + 1
        if last:
            break
    say("REFINE_FINISHED")


if __name__ == "__main__":
    main()
