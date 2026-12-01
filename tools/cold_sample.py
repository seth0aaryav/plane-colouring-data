"""
Cold random sampling (idea 65): are the structure law and the orbit law (tools/orbit_law.py) artefacts of how the 71
family colourings were found (many by searches seeded from earlier colourings, half of them mirror images)?
This draws separating colourings of open 4H4 from COLD random starts (a random colour phase per vertex, CaDiCaL, no seed
colouring, no circle points), extends each one to every circle point it can take (exactly, hexagon by hexagon, PC.maxadd),
re-checks the extension on the COMPLETE unit-distance graph (tools/check_mono_colouring.py, pair separated) and only then
writes its ".ok" marker, so it joins the shared family only if the exact check passed. For each verified colouring it
reports its blocked circle points against the structure law (exactly 2 per hexagon, never 60 deg apart) and the orbit law.
Formula: open 4H4, (0,0) = colour 0, (8/9,0) = colour 1, colour 3 banned at one neighbour of (8/9,0) (sound: swapping
colours 2 and 3 maps separating colourings to separating colourings and keeps blocked points blocked).
--selftest: the exact checker must PASS a verified family file and must REJECT the same colouring with one vertex
recoloured to clash with a neighbour (run before any sampling).
Usage: python -I tools/cold_sample.py [--minutes 12] [--attempt-minutes 4] [--seed 1] [--selftest]
"""
import argparse, os, random, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC
import orbit_law as OL
from pysat.solvers import Solver

CHECK = os.path.join(HERE, "check_mono_colouring.py")


def log(s):
    print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)


def check(pf, cf):
    v = subprocess.run([sys.executable, "-I", CHECK, pf, cf, "--pair"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    return "ALL CHECKS PASSED" in v, v


def selftest():
    pf = os.path.join(ROOT, "runs/mono/hitting_all/ext_0_points.txt"); cf = pf.replace("_points", "_colouring")
    ok, _ = check(pf, cf)
    col = [int(x) for x in open(cf).read().split()]
    u, v = PC.EDGES[len(PC.EDGES) // 2]; bad = list(col); bad[u] = bad[v]        # one interior edge made monochromatic
    with tempfile.TemporaryDirectory() as d:
        bf = os.path.join(d, "bad_colouring.txt"); open(bf, "w").write("".join(f"{x}\n" for x in bad))
        rejected = not check(pf, bf)[0]
    log(f"selftest: verified file passes: {ok}; corrupted copy (edge {u}-{v} monochromatic) rejected: {rejected}")
    return ok and rejected


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--minutes", type=float, default=12)
    ap.add_argument("--attempt-minutes", type=float, default=4); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(); t0 = time.time(); n = len(PC.O); rnd = random.Random(a.seed)
    if not selftest():
        log("SELFTEST FAILED - stop"); return
    if a.selftest:
        return
    lit = lambda v, c: 4 * v + c + 1
    adj = [[] for _ in range(n)]
    for u, v in PC.EDGES:
        adj[u].append(v); adj[v].append(u)
    F = [[lit(v, c) for c in range(4)] for v in range(n)] + [[-lit(u, c), -lit(v, c)] for u, v in PC.EDGES for c in range(4)]
    F += [[lit(PC.Z0, 0)], [lit(PC.Z1, 1)]]; w = adj[PC.Z1][0]; F.append([-lit(w, 3)])
    log(f"cold sampling of separating colourings of open 4H4: {n} points, {len(F)} clauses, seed {a.seed}, "
        f"{a.attempt_minutes} min per attempt, {a.minutes} min in all")
    k = 0; seen = {B for _, B in OL.family()}
    while time.time() - t0 < 60 * a.minutes:
        k += 1; t1 = time.time(); r = None
        with Solver(name="cadical195", bootstrap_with=F) as s:
            s.set_phases([lit(v, c) if c == pick else -lit(v, c) for v in range(n) for pick in [rnd.randrange(4)] for c in range(4)])
            while r is None and time.time() - t1 < 60 * a.attempt_minutes and time.time() - t0 < 60 * a.minutes:
                s.conf_budget(50000); r = s.solve_limited()
            model = s.get_model() if r else None
        if r is False:
            log(f"attempt {k}: UNSAT?! open 4H4 with the pair separated should be satisfiable - formula bug, stop"); return
        if not r:
            log(f"attempt {k}: no colouring in {time.time() - t1:.0f}s"); continue
        tr = {x for x in model if x > 0}; col = [next(c for c in range(4) if lit(v, c) in tr) for v in range(n)]
        ch = PC.maxadd(col)[0]; A = sorted(ch, key=lambda c: PC.ANG[c]); tag = f"fcS{a.seed}x{k}"
        pf = os.path.join(ROOT, f"runs/mono/hitting_all/ext_{tag}_points.txt"); cf = pf.replace("_points", "_colouring")
        if os.path.exists(cf):
            log(f"{cf} exists already - stop"); return
        with open(pf, "w") as f:
            f.write(f"# open 4H4 plus the {len(A)} circle points addable to a COLD random-start colouring (cold_sample seed {a.seed}, attempt {k})\n"
                    "# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
            f.write("".join(" ".join(map(str, p)) + "\n" for p in PC.O + A))
        open(cf, "w").write("".join(f"{x}\n" for x in col + [ch[c] for c in A]))
        ok, v = check(pf, cf)
        if not ok:
            log(f"attempt {k}: colouring found but its extension FAILED the complete-graph check - not added"); continue
        open(cf + ".ok", "w").write(v[-400:])
        B = frozenset(c for c in PC.SPOKES if c not in ch)
        per = [sorted(c for c in B if OL.kof[c] == h) for h in range(-4, 5)]
        two = all(len(p) == 2 for p in per)
        adjacent = any(abs(((OL.EA[p[0]] - OL.EA[p[1]] + 180) % 360) - 180) < 61 for p in per if len(p) == 2)
        law = OL.law_of(B) if two else None
        lawtxt = ("orbit law holds, s = " + "/".join(str(law[c][1]) for c in ("even", "odd"))) if law and None not in law.values() else "orbit law FAILS"
        log(f"attempt {k}: VERIFIED separating colouring in {time.time() - t1:.0f}s, extension {len(A)} circle points (ext_{tag}); "
            f"blocked per hexagon {[len(p) for p in per]}; {'some blocked pair 60 deg apart' if adjacent else 'no blocked pair 60 deg apart'}; "
            f"{lawtxt}; blocked set {'already seen' if B in seen else 'NEW'}")
    log(f"done: {k} attempts in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
