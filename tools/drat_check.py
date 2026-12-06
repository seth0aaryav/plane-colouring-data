"""
Independent proof check for a "not 4-colourable" formula.

A SAT solver saying "no colouring exists" has to be trusted. This tool removes that trust:

  1. CaDiCaL 1.9.5 solves the formula and writes down every clause it learns (a DRAT proof).
  2. drat-trim, a separate small program by another author, replays that proof. It accepts a
     learned clause only if it follows by unit propagation, so "s VERIFIED" does not depend on
     the solver being correct.
  3. drat-trim also reports which clauses of the formula the proof really used (the core).
     With --points, the points whose clauses are in the core are written out: by the argument
     below they still form a graph that is not 4-colourable, usually a smaller one.

Why the core gives a smaller graph: take the points whose "has a colour" clause or fixed-colour
clause is in the core. If the graph on just those points had a 4-colouring, give every other
point no colour at all; every core clause would then be satisfied, but the core has no solution.
The smaller graph is only a candidate until certify.py proves it from its own point file.

What is NOT covered: that the formula encodes the graph correctly (tools/udg.py, a few lines),
and the exact arithmetic that decides which pairs of points are at distance 1.

Usage:
  python -I tools/drat_check.py formula.cnf [--points graph.txt] [--proof-dir proofs]
                                [--max-proof-gb 2.5] [--check-hours 48] [--reuse-proof]
"""

import argparse
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DRAT_TRIM = os.path.join(ROOT, "third_party", "bin", "drat-trim")


def say(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def write_proof(cnf_path, proof_path):
    """Solve with CaDiCaL 1.9.5 and keep its proof on disk. Returns True if a colouring exists."""
    from pysat import solvers as S
    from pysat.formula import CNF

    class OnDisk:                       # PySAT keeps proofs in a temporary file; keep it instead
        @staticmethod
        def TemporaryFile(*a, **k):
            return open(proof_path, "w+b")

    S.tempfile = OnDisk
    formula = CNF(from_file=cnf_path)
    solver = S.Cadical195(bootstrap_with=formula.clauses, with_proof=True)
    answer = solver.solve()
    S.pysolvers.flushpr(solver.prfp)
    solver.delete()
    return answer


def read_core(core_path):
    """Vertices whose 'has a colour' clause or fixed-colour clause is in the core."""
    alo, fixed, edges = set(), set(), 0
    for line in open(core_path):
        if not line.strip() or line[0] in "pc":
            continue
        lits = [int(x) for x in line.split()[:-1]]
        if all(x > 0 for x in lits):
            (alo if len(lits) == 4 else fixed).update((x - 1) // 4 for x in lits)
        else:
            edges += 1
    return alo, fixed, edges


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cnf")
    ap.add_argument("--points", default=None, help="point file the formula was made from")
    ap.add_argument("--proof-dir", default=os.path.join(ROOT, "proofs"))
    ap.add_argument("--max-proof-gb", type=float, default=2.5)
    ap.add_argument("--check-hours", type=float, default=48.0)
    ap.add_argument("--reuse-proof", action="store_true")
    args = ap.parse_args()

    base = os.path.splitext(os.path.basename(args.cnf))[0]
    os.makedirs(args.proof_dir, exist_ok=True)
    proof = os.path.join(args.proof_dir, base + ".drat")
    core = os.path.join(args.proof_dir, base + "_core.cnf")

    if args.reuse_proof and os.path.exists(proof):
        say(f"re-using the proof already on disk ({os.path.getsize(proof) / 1e9:.2f} GB)")
    else:
        say(f"CaDiCaL 1.9.5 is solving {os.path.relpath(args.cnf, ROOT)} and writing its proof")
        t0 = time.time()
        answer = write_proof(args.cnf, proof)
        say(f"solver answer: {'a 4-colouring EXISTS' if answer else 'no 4-colouring'} "
            f"({time.time() - t0:.0f}s); proof file {os.path.getsize(proof) / 1e9:.2f} GB")
        if answer is not False:
            print("RESULT: NOT CHECKED - the solver did not say 'no 4-colouring'")
            sys.exit(2)

    gb = os.path.getsize(proof) / 1e9
    if gb > args.max_proof_gb:
        print(f"RESULT: NOT CHECKED - the proof is {gb:.1f} GB, over the {args.max_proof_gb:g} GB limit "
              f"set for this run (the checker needs about three times that in memory)")
        sys.exit(3)

    say("drat-trim is checking the proof")
    t0 = time.time()
    cmd = [DRAT_TRIM, args.cnf, proof, "-i", "-w", "-t", str(int(args.check_hours * 3600)), "-c", core]
    out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(out.rstrip(), flush=True)
    verdicts = re.findall(r"^s (.+)$", out, flags=re.M)
    say(f"checker finished ({time.time() - t0:.0f}s): {verdicts or 'no verdict line'}")
    if verdicts != ["VERIFIED"]:
        print("RESULT: PROOF NOT VERIFIED")
        sys.exit(1)

    print(f"RESULT: PROOF VERIFIED by drat-trim - {os.path.relpath(args.cnf, ROOT)} has no solution")
    if os.path.exists(core):
        alo, fixed, edges = read_core(core)
        keep = sorted(alo | fixed)
        print(f"core: {len(keep)} points ({len(alo)} 'has a colour' clauses, {len(fixed)} fixed-colour "
              f"clauses), {edges} edge clauses")
        if args.points:
            lines = [l for l in open(args.points).read().splitlines() if l.strip() and not l.lstrip().startswith("#")]   # comment lines are not points
            if keep and keep[-1] < len(lines):
                out_points = os.path.join(args.proof_dir, base + "_core_points.txt")
                with open(out_points, "w") as f:
                    f.write("\n".join(lines[i] for i in keep) + "\n")
                print(f"core graph: {len(keep)} of {len(lines)} points written to "
                      f"{os.path.relpath(out_points, ROOT)} (a candidate until certify.py proves it)")
            else:
                print("core graph: not written, the point file does not match the formula")


if __name__ == "__main__":
    main()
