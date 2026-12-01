"""
Pooled final check for the inner-pair searches (1 Dec 2026).
Every few minutes: build the generator formula (the points of O within distance RG of the midpoint of (8/9,0) and y_A,
properly 4-coloured, at most one colour on the core points within RC, colour(8/9) = 0, colour(y_A) != 0) together with
ALL learned clauses of all searches and all 24 colour renamings of each (sound: each learned clause is implied by O, and
O's colouring problem is invariant under renaming the colours), and ask CaDiCaL. While it is SAT the searches go on.
If it is UNSAT, O forces the pair: the script then re-solves with Kissat, writes a DRAT proof with CaDiCaL and checks it
with drat-trim, and reports CERTIFIED only if all three agree (the learned clauses are re-checked separately by
tools/certify_inner_pair_loop.py).
Usage: python -I tools/inner_pair_pool.py OUTDIR "GLOB1,GLOB2" [--rc 0.2] [--rg 1.0] [--every 180] [--hours 10]
"""
import glob, itertools, math, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
from pysat.solvers import Solver
from pysat.formula import CNF

args = sys.argv[1:]
def opt(name, default):
    return type(default)(args[args.index(name) + 1]) if name in args else default
out, globs = args[0], args[1].split(",")
rc, rg, every, hours = opt("--rc", 0.2), opt("--rg", 1.0), opt("--every", 180), opt("--hours", 10.0)
os.makedirs(out, exist_ok=True)
D = 2592
flt = lambda p: ((p[0] + p[3] * math.sqrt(33)) / D, (p[5] * math.sqrt(3) + p[6] * math.sqrt(11)) / D)
n = len(PC.O); A_, B_ = PC.Z1, PC.OIDX[(-1728, 0, 0, 576, 0, -576, 576, 0)]
pa, pb = flt(PC.O[A_]), flt(PC.O[B_]); m = ((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2)
dist = [math.dist(flt(p), m) for p in PC.O]
C = [i for i in range(n) if dist[i] <= rc]; G = [i for i in range(n) if dist[i] <= rg]; gs = set(G)
x = lambda i, c: 4 * i + c + 1
FG = [[x(i, c) for c in range(4)] for i in G]
FG += [[-x(i, c1), -x(i, c2)] for i in C for c1 in range(4) for c2 in range(c1 + 1, 4)]
FG += [[-x(i, c), -x(j, c)] for i, j in PC.EDGES if i in gs and j in gs for c in range(4)]
FG += [[x(A_, 0)], [-x(B_, 0)]]
PERMS = list(itertools.permutations(range(4)))
def renamed(cl):
    return {tuple(sorted(-(4 * ((abs(l) - 1) // 4) + sg[(abs(l) - 1) % 4] + 1) for l in cl)) for sg in PERMS}
t0 = time.time(); last = -1
while time.time() - t0 < hours * 3600:
    learned = set()
    for pat in globs:
        for f in glob.glob(pat):
            for line in open(f):
                if line.strip() and line.endswith("\n"):
                    learned.add(tuple(sorted(int(t) for t in line.split()[:-1])))
    if len(learned) == last:
        time.sleep(every); continue
    last = len(learned)
    allr = set()
    for c in learned:
        allr |= renamed(c)
    cls = FG + [list(c) for c in sorted(allr)]
    f = os.path.join(out, "pooled.cnf")
    with open(f, "w") as g:
        g.write(f"p cnf {4 * n} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
    t1 = time.time()
    r = subprocess.run(["/opt/homebrew/bin/cadical", "-q", "-t", "600", f], capture_output=True, text=True).stdout
    ans = "SAT" if "s SATISFIABLE" in r else ("UNSAT" if "s UNSATISFIABLE" in r else "UNKNOWN")
    print(f"{time.strftime('%H:%M:%S')} pooled: {len(learned)} learned clauses, {len(allr)} with renamings: {ans} "
          f"({time.time() - t1:.0f}s)", flush=True)
    if ans == "UNSAT":
        with Solver(name="kissat404", bootstrap_with=CNF(from_file=f).clauses) as s:
            k = s.solve()
        dr = os.path.join(out, "pooled.drat")
        r2 = subprocess.run(["/opt/homebrew/bin/cadical", "-q", f, dr], capture_output=True, text=True).stdout
        r3 = subprocess.run([os.path.expanduser("~/Desktop/plane-colouring/third_party/bin/drat-trim"), f, dr],
                            capture_output=True, text=True).stdout
        ok = (k is False) and ("s UNSATISFIABLE" in r2) and ("s VERIFIED" in r3)
        print(f"{time.strftime('%H:%M:%S')} Kissat {'UNSAT' if k is False else k}; CaDiCaL with proof "
              f"{'UNSAT' if 's UNSATISFIABLE' in r2 else 'NOT UNSAT'}; drat-trim {'VERIFIED' if 's VERIFIED' in r3 else 'NOT VERIFIED'}", flush=True)
        print("RESULT:", "CERTIFIED - O forces (8/9,0) ~ y_A, given the learned clauses (re-checked separately)" if ok
              else "UNSAT claim NOT confirmed by all checks", flush=True)
        break
