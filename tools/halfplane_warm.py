"""
Warm-started version of tools/arc_shift_test.py (same question, same 28 half-plane sets of circle points).

For each maximal set W of unit-circle points of 4H4 lying in an open half-plane, the formula F_W = the closed-disk
mono-pair formula with the circle points outside W deleted is solved by CaDiCaL 1.9.5 with its initial phases set
from known separating colourings of related formulas (the 0.9999 lens, the open disk), mapped point by point. A model
is accepted only after it is checked here against EVERY clause of F_W (and it separates the pair, since F_W contains
both unit clauses). SATISFIABLE = W does not force the pair. Budget overrun = unknown.
Usage: python -I tools/halfplane_warm.py runs/mono/m_1 MODEL:POINTS [MODEL:POINTS ...] [--budget 3000000]
"""
import argparse, math, os, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from pysat.solvers import Solver
import monopair as M

S3, S11 = math.sqrt(3), math.sqrt(11)
THETA = 2 * math.degrees(math.asin(9 / 16))


def pts(f):
    return [tuple(map(int, l.split())) for l in open(f) if l.strip() and not l.startswith("#")]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("prefix"); ap.add_argument("models", nargs="+")
    ap.add_argument("--budget", type=int, default=3000000)
    a = ap.parse_args(); t0 = time.time()
    body = []
    for l in open(a.prefix + ".cnf"):
        if l[0] in "pc" or not l.strip():
            continue
        body.append(list(map(int, l.split()))[:-1])
    P = pts(a.prefix + "_points.txt"); idx = {p: i for i, p in enumerate(P)}
    bd = [i for i, p in enumerate(P) if M.sq_norm_num(p) == [M.DEN * M.DEN, 0, 0, 0]]
    fl = lambda c: (c[0] + c[1] * S3 + c[2] * S11 + c[3] * S3 * S11) / M.DEN
    ang = {i: math.degrees(math.atan2(fl(P[i][4:]), fl(P[i][:4]))) % 360 for i in bd}
    mir = {i: idx[P[i][:4] + tuple(-c for c in P[i][4:])] for i in bd}
    wins = {frozenset(j for j in bd if (ang[j] - ang[i]) % 360 < 180 - 1e-9) for i in bd}
    wins = [W for W in wins if not any(W < V for V in wins)]
    canon = {}
    for W in wins:
        key = min(tuple(sorted(W)), tuple(sorted(mir[j] for j in W)))
        canon.setdefault(key, W)
    tests = list(canon.values())
    phases = []
    for spec in a.models:
        mf, pf = spec.split(":")
        Q = pts(pf); den = int(re.search(r"/(\d+)\s*$", open(pf).readline()).group(1))
        assert den == M.DEN, f"{pf}: denominator {den} != {M.DEN}"
        true = set(int(x) for x in open(mf).read().split() if int(x) > 0)
        ph = []
        for k, q in enumerate(Q):
            if q in idx:
                v = idx[q]
                ph += [(4 * v + c + 1) if (4 * k + c + 1) in true else -(4 * v + c + 1) for c in range(4)]
        phases.append((os.path.basename(mf), ph))
    print(f"{a.prefix}: {len(P)} points, {len(bd)} circle points, {len(tests)} half-plane sets (up to the mirror); "
          f"warm starts: {[(n, len(p) // 4) for n, p in phases]}", flush=True)
    res = []
    for k, W in enumerate(tests):
        drop = set(bd) - set(W)
        F = [c for c in body if not (all(l > 0 for l in c) and all((l - 1) // 4 in drop for l in c))]
        arc = sorted(ang[j] for j in W)
        gaps = [((arc[(i + 1) % len(arc)] - arc[i]) % 360, i) for i in range(len(arc))]
        g = max(gaps)[1]; lo, hi = arc[(g + 1) % len(arc)], arc[g]
        verdict = "unknown"
        for name, ph in phases:
            t1 = time.time()
            with Solver(name="cadical195", bootstrap_with=F) as sv:
                sv.set_phases(ph); sv.conf_budget(a.budget)
                r = sv.solve_limited()
                if r is True:
                    true = set(l for l in sv.get_model() if l > 0)
                    ok = all(any((l > 0 and l in true) or (l < 0 and -l not in true) for l in c) for c in F)
                    verdict = f"NOT forced (checked colouring; warm start {name}, {time.time() - t1:.0f}s)" if ok else "MODEL CHECK FAILED"
                    break
                if r is False:
                    verdict = f"FORCED according to CaDiCaL ({time.time() - t1:.0f}s) - to be re-proved by both solvers"
                    break
        res.append(verdict)
        print(f"  set {k}: {len(W)} circle points, angles {lo:.1f}..{hi:.1f} (span {(hi - lo) % 360:.1f}) -> {verdict} "
              f"({time.time() - t0:.0f}s)", flush=True)
    print(f"RESULT: {sum(v.startswith('NOT') for v in res)} of {len(tests)} half-plane sets do NOT force the pair, "
          f"{sum(v.startswith('FORCED') for v in res)} forced, {sum(v == 'unknown' for v in res)} unknown")


if __name__ == "__main__":
    main()
