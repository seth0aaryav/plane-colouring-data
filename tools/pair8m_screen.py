"""
Screen the only pairs that a part of Parts' lattice can force.

By the classification of the 4-colourings of M (structure/: the forced-pair corollary), a finite subgraph of M can force two points to
share a colour only if their difference lies in 8M: otherwise a global flip colouring separates them, and it restricts
to a proper colouring of the subgraph. So for the open gadget O plus a window W of circle points, the candidates for a
forced pair (0, y) with 1/2 <= |y| < 1 are the points of 8M inside the open unit disk.

For each candidate y and each window W (the circle points in a half-open arc of length A < pi - alpha, where
2|y| sin(alpha/2) = 1, so that the half-plane shift argument (tools/arc_shift_test.py) applies to the pair (0, y)), the formula "O u W properly 4-coloured,
colour(0) = 0, colour(w0) = 1 for the first w0 in W, colour(y) != 0" is given to CaDiCaL with a time limit.
SAT: W does not force (0, y). UNSAT: (0, y) is FORCED by O u W - re-check with Kissat and a DRAT proof before use.

Usage: python -I tools/pair8m_screen.py OUTDIR [--seconds 60] [--arc-slack 0.5]
"""
import argparse, math, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pair_cegar as PC
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "structure"))
import check_ring_rigidity as RR
from check_lattice_colourings import lattices

ZERO = (0,) * 8
add = lambda p, q: tuple(a + b for a, b in zip(p, q))


def flt(p):
    x1, x33, y3, y11 = p[0], p[3], p[5], p[6]
    D = RR.DEN
    return ((x1 + x33 * math.sqrt(33)) / D, (y3 * math.sqrt(3) + y11 * math.sqrt(11)) / D)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--seconds", type=int, default=60)
    ap.add_argument("--arc-slack", type=float, default=0.5)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    S = RR.load_h4(); res = {s: RR.residues(s) for s in S}; LC = lattices(S, res); keys = list(LC)
    T = lambda p: (RR.residues(p) if p != ZERO else (0, 0)) + tuple(RR.reduce(RR.V4(p), LC[k]) for k in keys)
    t0 = T(ZERO)
    O = PC.O; idx = PC.OIDX; c0 = idx[ZERO]
    cand = []
    for p in O:
        if p == ZERO:
            continue
        r = math.hypot(*flt(p))
        if 0.5 <= r < 1 and T(p) == t0:
            cand.append((round(r, 6), round(math.degrees(math.atan2(flt(p)[1], flt(p)[0])) % 360, 2), p))
    cand.sort()
    print(f"points of 8M in the open gadget with 1/2 <= |y| < 1: {len(cand)}; lengths {sorted(set(c[0] for c in cand))}",
          flush=True)
    for c in cand:
        print(f"   |y| = {c[0]}, angle {c[1]}", flush=True)
    n = len(O)
    x = lambda i, col: 4 * i + col + 1
    base = [[x(i, col) for col in range(4)] for i in range(n)]
    for i, j in PC.EDGES:
        base += [[-x(i, col), -x(j, col)] for col in range(4)]
    spokes = sorted(PC.SPOKES, key=lambda s: PC.ANG[s])
    angs = [PC.ANG[s] for s in spokes]
    done = set()
    log = open(os.path.join(a.out, "screen.log"), "a")
    for r, ang, y in cand:
        alpha = math.degrees(2 * math.asin(1 / (2 * r)))
        A = 180 - alpha - a.arc_slack                       # arcs strictly shorter than pi - alpha
        yi = idx[y]
        for k0, s0 in enumerate(spokes):                    # arc [angs[k0], angs[k0] + A)
            W = [s for s, t in zip(spokes, angs) if (t - angs[k0]) % 360 < A]
            key = (y, tuple(sorted(W)))
            if key in done:
                continue
            done.add(key)
            wi = {s: n + t for t, s in enumerate(W)}
            cls = [c[:] for c in base]
            for s in W:
                i = wi[s]
                cls.append([x(i, col) for col in range(4)])
                for q in PC.NB[s]:
                    cls += [[-x(i, col), -x(q, col)] for col in range(4)]
                for d in PC.CC[s]:
                    if d in wi and wi[d] > i:
                        cls += [[-x(i, col), -x(wi[d], col)] for col in range(4)]
                cls += [[-x(c0, col), -x(i, col)] for col in range(4)]      # the centre is adjacent to every circle point
            cls += [[x(c0, 0)], [x(wi[W[0]], 1)], [-x(yi, 0)]]
            nv = 4 * (n + len(W))
            f = os.path.join(a.out, "cur.cnf")
            with open(f, "w") as g:
                g.write(f"p cnf {nv} {len(cls)}\n")
                g.write("".join(" ".join(map(str, c)) + " 0\n" for c in cls))
            t1 = time.time()
            r_ = subprocess.run(["/opt/homebrew/bin/cadical", "-q", "-t", str(a.seconds), f], capture_output=True, text=True)
            ans = "SAT" if "s SATISFIABLE" in r_.stdout else ("UNSAT" if "s UNSATISFIABLE" in r_.stdout else "UNKNOWN")
            line = (f"{time.strftime('%H:%M')} y |y|={r} angle {ang}: window {angs[k0]}..+{A:.1f} deg ({len(W)} circle points): "
                    f"{ans} ({time.time() - t1:.0f}s)")
            print(line, flush=True); log.write(line + "\n"); log.flush()
            if ans == "UNSAT":
                keep = os.path.join(a.out, f"FORCED_y{yi}_k{k0}.cnf"); os.replace(f, keep)
                print(f"   *** candidate FORCED pair: kept {keep}; re-check with Kissat and DRAT ***", flush=True)


if __name__ == "__main__":
    main()
