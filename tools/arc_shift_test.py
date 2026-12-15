"""
Can the radius-1 gadget be pushed strictly inside a smaller disk by moving the centre?

F is the mono-pair formula of 4H4 in the closed unit disk (tools/monopair.py, given a monopair output directory):
colour(0,0) = 0, colour(8/9,0) = 1 is unsatisfiable (Polymath16: the pair is forced). Strictly inside points
(|p| < 1) can be moved a little without leaving a disk of radius < 1; only the points ON the unit circle matter.

Shift argument. Let H be an open half-plane through the origin. If the gadget with all interior points but only
the circle points in H still forces the pair, and the same holds for the circle points in H - theta
(theta = 2 arcsin(9/16), the spindle angle), then copy 1 = gadget(H) and copy 2 = rotation by theta of
gadget(H - theta) have all their circle points in H; the union is not 4-colourable (the two far points are
1 apart), and moving the centre by a small eps into H puts every point strictly inside a disk of radius < 1.
So: if NO open half-plane H keeps the pair forced, this route to r5 < 1 is closed for this gadget.

Test. For every maximal set W of circle points inside some open half-plane (up to the mirror y -> -y, which
fixes both special points), the circle points outside W are deleted (their "has a colour" clause dropped) and
Kissat looks for a separating 4-colouring, checked against every clause by tools/solve_cnf.py.
SATISFIABLE = W does not force the pair. A time-out is reported as unknown (forcing is a hard UNSAT question).
Usage: python -I tools/arc_shift_test.py MONO_DIR OUTDIR [--workers 3] [--minutes 25]
"""
import argparse, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import monopair as M

S3, S11 = math.sqrt(3), math.sqrt(11)
THETA = 2 * math.degrees(math.asin(9 / 16))


def fl(c):
    return (c[0] + c[1] * S3 + c[2] * S11 + c[3] * S3 * S11) / M.DEN


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("prefix"); ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--minutes", type=float, default=25)
    a = ap.parse_args(); t0 = time.time(); os.makedirs(a.out, exist_ok=True)
    lines = [l for l in open(a.prefix + ".cnf") if l.strip() and l[0] not in "c"]
    head, body = lines[0], lines[1:]
    P = [tuple(map(int, l.split())) for l in open(a.prefix + "_points.txt") if l.strip() and not l.startswith("#")]
    bd = [i for i, p in enumerate(P) if M.sq_norm_num(p) == [M.DEN * M.DEN, 0, 0, 0]]
    ang = {i: math.degrees(math.atan2(fl(P[i][4:]), fl(P[i][:4]))) % 360 for i in bd}
    idx = {p: i for i, p in enumerate(P)}
    mir = {i: idx[P[i][:4] + tuple(-c for c in P[i][4:])] for i in bd}
    print(f"{a.prefix}: {len(P)} points, {len(bd)} on the unit circle; spindle angle {THETA:.4f} deg", flush=True)
    wins = set()
    for i in bd:
        W = frozenset(j for j in bd if (ang[j] - ang[i]) % 360 < 180 - 1e-9)
        wins.add(W)
    wins = [W for W in wins if not any(W < V for V in wins)]
    canon = {}
    for W in wins:
        Wm = frozenset(mir[j] for j in W)
        key = min(tuple(sorted(W)), tuple(sorted(Wm)))
        canon.setdefault(key, W)
    tests = sorted(canon.values(), key=lambda W: min(abs(((ang[j] + 180) % 360) - 180) for j in W))
    print(f"{len(wins)} maximal half-plane sets of circle points, {len(tests)} up to the mirror", flush=True)

    def run(k, W):
        drop = set(bd) - set(W)
        keep = [l for l in body if not (all(int(x) > 0 for x in l.split()[:-1]) and all((int(x) - 1) // 4 in drop for x in l.split()[:-1]))]
        f = os.path.join(a.out, f"halfplane_{k:02d}.cnf")
        with open(f, "w") as g:
            nv = head.split()[2]
            g.write(f"p cnf {nv} {len(keep)}\n" + "".join(keep))
        arc = sorted(ang[j] for j in W)
        desc = f"set {k}: {len(W)} circle points, angles {', '.join(f'{x:.1f}' for x in arc)}"
        try:
            r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), f, "kissat404"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=a.minutes * 60)
            out = r.stdout
            verdict = ("NOT forced (separating colouring found, checked)" if "SATISFIABLE (pair NOT forced)" in out and "True" in out
                       else "FORCED (unsatisfiable)" if "UNSATISFIABLE" in out else "unclear: " + out.strip()[-200:])
        except subprocess.TimeoutExpired:
            verdict = f"unknown (no answer in {a.minutes:g} min)"
        print(f"  {desc}\n    -> {verdict} ({time.time() - t0:.0f}s)", flush=True)
        return verdict

    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda kw: run(*kw), enumerate(tests)))
    nf = sum(v.startswith("NOT") for v in res)
    print(f"RESULT: {nf} of {len(tests)} half-plane sets do NOT force the pair, "
          f"{sum(v.startswith('FORCED') for v in res)} force it, {sum(v.startswith('unknown') for v in res)} unknown")


if __name__ == "__main__":
    main()
