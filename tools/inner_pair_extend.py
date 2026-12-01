"""
Extend a separating colouring of a sub-gadget to the whole open gadget O (1 Dec 2026).
The sub-gadget of O within distance 1.2 of the midpoint of (8/9,0) and y_A has colourings that separate the pair
(runs/mono/pairs_in_O/sub_rho1.2.cnf is satisfiable). Take one (CaDiCaL binary), fix its colours on the points within
distance R of the midpoint, and ask whether the whole of O can be coloured with these colours (the separation is then
inherited). SAT: an explicit colouring of O that separates the pair (checked on every edge of O; O does NOT force it).
UNSAT: this partial colouring does not extend (try a smaller R). Time-outs say nothing.
Usage: python -I tools/inner_pair_extend.py SECONDS R [R ...]
"""
import math, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
secs = int(sys.argv[1]); Rs = [float(t) for t in sys.argv[2:]]
D = 2592
flt = lambda p: ((p[0] + p[3] * math.sqrt(33)) / D, (p[5] * math.sqrt(3) + p[6] * math.sqrt(11)) / D)
n = len(PC.O); a, b = PC.Z1, PC.OIDX[(-1728, 0, 0, 576, 0, -576, 576, 0)]
pa, pb = flt(PC.O[a]), flt(PC.O[b]); m = ((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2)
dist = [math.dist(flt(p), m) for p in PC.O]
keep = [i for i in range(n) if dist[i] <= 1.2]
out = "runs/mono/pairs_in_O"
t0 = time.time()
r = subprocess.run(["/opt/homebrew/bin/cadical", "--modelalllits=true", f"{out}/sub_rho1.2.cnf"], capture_output=True, text=True)
assert "s SATISFIABLE" in r.stdout, "sub-gadget formula not solved"
pos = set()
for l in r.stdout.splitlines():
    if l.startswith("v "):
        pos |= {int(t) for t in l.split()[1:] if int(t) > 0}
col = {}
for t, i in enumerate(keep):
    for c in range(4):
        if 4 * t + c + 1 in pos:
            col[i] = c; break
# CaDiCaL 3.1 omits some variables from its model; complete the colouring greedily on the sub-gadget and verify it
ks = set(keep)
adjS = {i: [] for i in keep}
for i, j in PC.EDGES:
    if i in ks and j in ks:
        adjS[i].append(j); adjS[j].append(i)
for i in keep:
    if i not in col:
        used = {col[j] for j in adjS[i] if j in col}
        col[i] = next(c for c in range(4) if c not in used)
bad_sub = [(i, j) for i in keep for j in adjS[i] if j > i and col[i] == col[j]]
drop = {i for e in bad_sub for i in e}
print(f"completed the sub-gadget colouring: {len(bad_sub)} conflicting edges; {len(drop)} points left unfixed", flush=True)
assert col[a] != col[b] and a not in drop and b not in drop
print(f"sub-gadget colouring ({len(keep)} points) found in {time.time() - t0:.0f}s; colour(8/9) = {col[a]}, colour(y_A) = {col[b]}", flush=True)
x = lambda i, c: 4 * i + c + 1
base = [[x(i, c) for c in range(4)] for i in range(n)]
for i, j in PC.EDGES:
    base += [[-x(i, c), -x(j, c)] for c in range(4)]
for R in Rs:
    fixed = [i for i in keep if dist[i] <= R and i not in drop]
    cls = base + [[x(i, col[i])] for i in fixed]
    f = f"{out}/extend_R{R}.cnf"
    with open(f, "w") as g:
        g.write(f"p cnf {4 * n} {len(cls)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cls))
    t1 = time.time()
    rr = subprocess.run(["/opt/homebrew/bin/cadical", "--modelalllits=true", "-t", str(secs), f], capture_output=True, text=True)
    if "s SATISFIABLE" in rr.stdout:
        p2 = set()
        for l in rr.stdout.splitlines():
            if l.startswith("v "):
                p2 |= {int(t) for t in l.split()[1:] if int(t) > 0}
        colour = [next(c for c in range(4) if x(i, c) in p2) for i in range(n)]
        bad = sum(1 for i, j in PC.EDGES if colour[i] == colour[j])
        open(f"{out}/separating_colouring_O_R{R}.txt", "w").write("\n".join(map(str, colour)) + "\n")
        print(f"R {R}: {len(fixed)} points fixed -> SAT ({time.time() - t1:.0f}s): colouring of O with colour(8/9) = {colour[a]}, "
              f"colour(y_A) = {colour[b]}, monochromatic edges {bad}; O does NOT force the pair", flush=True)
        break
    ans = "UNSAT (this partial colouring does not extend)" if "s UNSATISFIABLE" in rr.stdout else "UNKNOWN"
    print(f"R {R}: {len(fixed)} points fixed -> {ans} ({time.time() - t1:.0f}s)", flush=True)
