"""
Warm-started search for a colouring of the whole open gadget O that separates (8/9,0) and y_A (1 Dec 2026).
1) Solve the sub-gadget of O within distance RHO of the midpoint of the pair (separation required) and keep its model.
2) Solve the whole of O with separation required, with initial phases taken from that model (points outside the
   sub-gadget get phases from a flip colouring: rho_P, which is proper on O). A solution is an explicit colouring of O
   that separates the pair (checked here on every edge of O). A time-out says nothing.
Usage: python -I tools/inner_pair_warm.py RHO SECONDS
"""
import math, os, sys, time, threading
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC, f4_colouring as F4
from pysat.solvers import Solver
rho, secs = float(sys.argv[1]), float(sys.argv[2])
D = 2592
flt = lambda p: ((p[0] + p[3] * math.sqrt(33)) / D, (p[5] * math.sqrt(3) + p[6] * math.sqrt(11)) / D)
n = len(PC.O); a, b = PC.Z1, PC.OIDX[(-1728, 0, 0, 576, 0, -576, 576, 0)]
pa, pb = flt(PC.O[a]), flt(PC.O[b]); m = ((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2)
x = lambda i, c: 4 * i + c + 1
def formula(keep):
    ks = set(keep)
    cls = [[x(i, c) for c in range(4)] for i in keep]
    for i, j in PC.EDGES:
        if i in ks and j in ks:
            cls += [[-x(i, c), -x(j, c)] for c in range(4)]
    return cls + [[x(a, 0)], [-x(b, 0)]]
sub = [i for i, p in enumerate(PC.O) if math.dist(flt(p), m) <= rho]
t0 = time.time()
with Solver(name="cadical195", bootstrap_with=formula(sub)) as s:
    assert s.solve(); M = [l for l in s.get_model() if l > 0]
col = {((l - 1) // 4): (l - 1) % 4 for l in M}
print(f"sub-gadget rho {rho}: {len(sub)} points, separating colouring found ({time.time() - t0:.0f}s)", flush=True)
r0 = [F4.residues(p)[0] if p != (0,) * 8 else 0 for p in PC.O]
phases = []
for i in range(n):
    c = col.get(i, r0[i])
    phases += [x(i, c)] + [-x(i, k) for k in range(4) if k != c]
cls = formula(list(range(n)))
for name in ("cadical195", "glucose4"):
    try:
        s = Solver(name=name, bootstrap_with=cls); s.set_phases(phases); break
    except NotImplementedError:
        s.delete(); continue
print(f"whole gadget: {n} points, {len(PC.EDGES)} edges; solver {name} with phases from the sub-gadget", flush=True)
timer = threading.Timer(secs, s.interrupt); timer.start()
t1 = time.time(); r = s.solve_limited(expect_interrupt=True); timer.cancel()
if r:
    M2 = set(l for l in s.get_model() if l > 0)
    colour = [next(c for c in range(4) if x(i, c) in M2) for i in range(n)]
    bad = sum(1 for i, j in PC.EDGES if colour[i] == colour[j])
    out = "runs/mono/pairs_in_O/separating_colouring_O.txt"
    open(out, "w").write("\n".join(map(str, colour)) + "\n")
    print(f"RESULT: SEPARATING colouring of the whole open gadget found ({time.time() - t1:.0f}s): monochromatic edges {bad}; "
          f"colour(8/9) = {colour[a]}, colour(y_A) = {colour[b]}; saved {out}", flush=True)
else:
    print(f"RESULT: {'UNSAT (forced) - certify!' if r is False else 'no answer'} after {time.time() - t1:.0f}s", flush=True)
s.delete()
