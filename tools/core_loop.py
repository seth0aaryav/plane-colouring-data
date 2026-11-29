"""
Repeated shrinking through checked proofs.

Each round:
  1. take the smallest point set saved by ANY search on g8168 (runs/g8168_*/best_vertices.txt);
  2. write its 4-colouring formula, have CaDiCaL write a full DRAT proof, and check it with
     drat-trim (tools/drat_check.py) - so this set gets an independent, checked proof;
  3. drat-trim reports which points the proof used (the core). By the lemma in drat_check.py
     those points alone are still not 4-colourable;
  4. CaDiCaL and Kissat prove the core graph again from its own point file (tools/certify.py);
     only if BOTH say "no 4-colouring" is it saved, as runs/g8168_resume_core<k>/ (so the other
     searches and the evening report pick it up) and as results/g8168_<N>_points*.

Usage (from the project folder):
  python -I tools/core_loop.py [--rounds 10] [--copy-to OTHER_PROJECT_FOLDER]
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
sys.path.insert(0, HERE)
import udg

ANC = os.path.join(ROOT, "data", "shukla_2611.06269", "anc")
DISK = ["7/16", "-1693/5000", "23/20"]


def say(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def smallest():
    best = None
    for p in glob.glob(os.path.join(ROOT, "runs", "g8168_*", "best_vertices.txt")):
        try:
            k = sum(1 for l in open(p) if l.strip())
        except OSError:
            continue
        if k and (best is None or k < best[0]):
            best = (k, p)
    return best


def other_checker_running():
    out = subprocess.run(["pgrep", "-x", "drat-trim"], stdout=subprocess.PIPE, text=True).stdout
    return bool(out.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--copy-to", default=None)
    args = ap.parse_args()

    A = udg.load_points(os.path.join(ANC, "g8168.txt"))
    work = os.path.join(ROOT, "runs", "core_loop")
    os.makedirs(work, exist_ok=True)
    tried = set()

    for k in range(1, args.rounds + 1):
        while other_checker_running():          # one drat-trim at a time: it needs several GB of memory
            time.sleep(60)
        n0, src = smallest()
        verts = sorted(int(x) for x in open(src).read().split())
        if tuple(verts) in tried:
            say(f"round {k}: nothing new to try (smallest is still {n0}); waiting 30 minutes")
            time.sleep(1800)
            continue
        tried.add(tuple(verts))
        base = os.path.join(work, f"round{k}_{n0}")
        udg.save_points(base + ".txt", A[verts])
        E = udg.unit_edges(A[verts])
        tri = udg.best_triangle(udg.adjacency(n0, E))
        cnf = udg.colouring_cnf(n0, E, 4, tri)
        with open(base + ".cnf", "w") as f:
            f.write(f"p cnf {n0 * 4} {len(cnf)}\n")
            for c in cnf:
                f.write(" ".join(map(str, c)) + " 0\n")
        say(f"round {k}: {n0} points from {os.path.relpath(src, ROOT)}; making and checking a DRAT proof")

        log = base + "_drat.txt"
        with open(log, "w") as f:
            r = subprocess.run([PY, "-I", os.path.join(HERE, "drat_check.py"), base + ".cnf",
                                "--points", base + ".txt", "--proof-dir", work], stdout=f, stderr=subprocess.STDOUT)
        try:
            os.remove(base + ".drat")            # 1-2 GB each; the verdict and core are kept
        except OSError:
            pass
        text = open(log).read()
        if "RESULT: PROOF VERIFIED" not in text:
            say(f"round {k}: proof NOT verified (exit {r.returncode}); see {os.path.relpath(log, ROOT)}")
            continue
        say(f"round {k}: drat-trim VERIFIED the {n0}-point formula")

        core_pts = base + "_core_points.txt"
        if not os.path.exists(core_pts):
            say(f"round {k}: no core written")
            continue
        C = udg.load_points(core_pts)
        n1 = len(C)
        if n1 >= n0:
            say(f"round {k}: the core uses all {n0} points; no gain this round")
            continue
        index = {tuple(row): i for i, row in enumerate(A.tolist())}
        core_verts = sorted(index[tuple(row)] for row in C.tolist())

        say(f"round {k}: core has {n1} points; proving it with two solvers")
        procs = []
        for s in ("cadical195", "kissat404"):
            cmd = [PY, "-I", os.path.join(HERE, "certify.py"), core_pts, *DISK,
                   "--parent", os.path.join(ANC, "g8168.txt"),
                   "--parent-colouring", os.path.join(ANC, "g8168_5colouring.txt"), "--solvers", s]
            if s == "cadical195":
                cmd += ["--cnf", base + "_core.cnf"]
            procs.append((s, subprocess.Popen(cmd, stdout=open(f"{base}_core_{s}.txt", "w"),
                                              stderr=subprocess.STDOUT)))
        ok = True
        for s, p in procs:
            p.wait()
            out = open(f"{base}_core_{s}.txt").read()
            ok &= (f"according to {s}: False" in out) and ("RESULT: CERTIFIED" in out)
        if not ok:
            say(f"round {k}: the {n1}-point core was NOT proved by both solvers; not saved")
            continue

        run_dir = os.path.join(ROOT, "runs", f"g8168_resume_core{k}")
        os.makedirs(run_dir, exist_ok=True)
        with open(os.path.join(run_dir, "best_vertices.txt"), "w") as f:
            f.write("\n".join(map(str, core_verts)) + "\n")
        udg.save_points(os.path.join(run_dir, "best_graph.txt"), A[core_verts])
        res = os.path.join(ROOT, "results", f"g8168_{n1}_points")
        shutil.copyfile(core_pts, res + ".txt")
        shutil.copyfile(base + "_core.cnf", res + ".cnf")
        for s in ("cadical195", "kissat404"):
            shutil.copyfile(f"{base}_core_{s}.txt", f"{res}_{s}.txt")
        shutil.copyfile(log, os.path.join(ROOT, "results", f"g8168_{n0}_points_drat_verified.txt"))
        say(f"round {k}: SAVED {n1} points, proved by CaDiCaL and Kissat "
            f"(and the {n0}-point set it came from has a drat-trim-checked proof)")
        if args.copy_to:
            for p in glob.glob(res + "*") + [os.path.join(ROOT, "results", f"g8168_{n0}_points_drat_verified.txt")]:
                shutil.copy(p, os.path.join(args.copy_to, "results"))
    say("CORE_LOOP_FINISHED")


if __name__ == "__main__":
    main()
