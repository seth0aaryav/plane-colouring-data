"""Scan windows of consecutive circle points (arc below pi - theta = 111.54 degrees, the half-plane shift argument (tools/arc_shift_test.py)) for the smallest
flip set: for each window, build the switched formula once (tools/flip_hyp_min.build), check the flip half
(all of Q UNSAT), then run ORDERS random deletion orders and keep the smallest minimal set. ROOT is a checkout of this repository (ROOT/tools/flip_hyp_min.py builds the formulas).
Usage: python -I scan_flip.py ROOT OUT.tsv KMIN KMAX ORDERS"""
import math, os, random, sys, time
lab, out, kmin, kmax, R = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
sys.path.insert(0, os.path.join(lab, "tools")); os.chdir(lab)
import flip_hyp_min as FH
from pysat.solvers import Solver
H = [tuple(int(v) for v in l.split()) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "polymath_4h4", "H4.txt")) if l.strip() and not l.startswith("#")]
S33, S3, S11, DEN = math.sqrt(33), math.sqrt(3), math.sqrt(11), 2592
ang = sorted(round(math.degrees(math.atan2((p[5] * S3 + p[6] * S11) / DEN, (p[0] + p[3] * S33) / DEN)) % 360, 1) for p in H if any(p))
assert len(ang) == 54
LIM = 180 - 2 * math.degrees(math.asin(9 / 16))
f = open(out, "a")
best_all = None
for k in range(kmin, kmax + 1):
    for s0 in range(54):
        W = [ang[(s0 + i) % 54] for i in range(k)]
        span = (W[-1] - W[0]) % 360
        if span >= LIM - 1e-9:
            continue
        t0 = time.time()
        B = FH.build(W); K, sw = B["K"], B["switch"]
        s = Solver(name="cadical195", bootstrap_with=B["FF"] + B["base"] + B["guarded"])
        if s.solve(assumptions=[sw[v] for v in K]):
            f.write(f"{k}\t{W[0]}..{W[-1]}\t{len(K)}\tflip-half-fails\t\n"); f.flush(); s.delete(); continue
        core = sorted(v for v in K if sw[v] in set(s.get_core() or []))
        best = None
        for r in range(R):
            cur = list(core); random.Random(r).shuffle(cur); i = 0
            while i < len(cur):
                trial = cur[:i] + cur[i + 1:]
                if s.solve(assumptions=[sw[v] for v in trial]) is False:
                    cs = set(s.get_core() or []); cur = [v for v in trial if sw[v] in cs]
                else:
                    i += 1
            if best is None or len(cur) < len(best):
                best = sorted(cur)
        s.delete()
        f.write(f"{k}\t{W[0]}..{W[-1]}\t{len(K)}\t{len(best)}\t{' '.join(map(str, best))}\n"); f.flush()
        if best_all is None or len(best) < best_all[0]:
            best_all = (len(best), k, W[0], W[-1])
            print(f"[{time.strftime('%H:%M:%S')}] new best {len(best)} points: k={k} window {W[0]}..{W[-1]} ({time.time() - t0:.1f}s)", flush=True)
print(f"[{time.strftime('%H:%M:%S')}] DONE; best {best_all}", flush=True)
