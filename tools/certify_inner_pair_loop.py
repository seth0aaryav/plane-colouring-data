"""
Re-check every learned clause of the inner-pair searches as it appears (1 Dec 2026).
For each new clause in the given learned.cnf files: "O properly 4-coloured + the clause's negation" must be UNSAT for the
CaDiCaL binary and for Kissat (PySAT). Results are appended to OUT (one line per clause: verdicts and the clause), so a
final claim can cite them; a clause that is not confirmed by both is reported loudly.
Usage: python -I tools/certify_inner_pair_loop.py OUT FILE [FILE ...] [--hours 8] [--seconds 120]
"""
import glob, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver

args = sys.argv[1:]
hours = float(args[args.index("--hours") + 1]) if "--hours" in args else 8
secs = int(args[args.index("--seconds") + 1]) if "--seconds" in args else 120
args = [a for k, a in enumerate(args) if a not in ("--hours", "--seconds") and (k == 0 or args[k - 1] not in ("--hours", "--seconds"))]
out, files = args[0], args[1:]
n = len(PC.O)
x = lambda i, c: 4 * i + c + 1
base = [[x(i, c) for c in range(4)] for i in range(n)]
base += [[-x(i, c1), -x(i, c2)] for i in range(n) for c1 in range(4) for c2 in range(c1 + 1, 4)]
for i, j in PC.EDGES:
    base += [[-x(i, c), -x(j, c)] for c in range(4)]
head = "".join(" ".join(map(str, c)) + " 0\n" for c in base)
done = set()
if os.path.exists(out):
    for l in open(out):
        if "|" in l:
            done.add(tuple(int(t) for t in l.split("|")[-1].split()))
tmp = out + ".tmp.cnf"
t0 = time.time()
while time.time() - t0 < hours * 3600:
    new = []
    for pat in files:
        for f in glob.glob(pat):
            for line in open(f):
                if line.strip() and line.endswith("\n"):
                    c = tuple(sorted(int(t) for t in line.split()[:-1]))
                    if c and c not in done and c not in new:
                        new.append(c)
    if not new:
        time.sleep(60); continue
    for c in new:
        units = [[-l] for l in c]
        with open(tmp, "w") as g:
            g.write(f"p cnf {4 * n} {len(base) + len(units)}\n" + head + "".join(f"{u[0]} 0\n" for u in units))
        r1 = subprocess.run(["/opt/homebrew/bin/cadical", "-q", "-t", str(secs), tmp], capture_output=True, text=True).stdout
        with Solver(name="kissat404", bootstrap_with=base + units) as s:
            r2 = s.solve()
        v1 = "UNSAT" if "s UNSATISFIABLE" in r1 else "NOT-UNSAT"
        v2 = "UNSAT" if r2 is False else "NOT-UNSAT"
        with open(out, "a") as g:
            g.write(f"{time.strftime('%H:%M:%S')} cadical {v1} kissat {v2} | {' '.join(map(str, c))}\n")
        if v1 != "UNSAT" or v2 != "UNSAT":
            print(f"*** clause NOT confirmed by both solvers: {c} ({v1}, {v2})", flush=True)
        done.add(c)
