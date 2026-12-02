"""
Independent re-proof of a forcing gadget for any direction set H_m and either forced pair (2 Dec 2026).

Reads POINTS (8 integers per line over DEN = 2 * 6^m; columns x1 x3 x11 x33 y1 y3 y11 y33 with x3 = x11 = y1 = y33 = 0),
generates the 6(2m+1) unit vectors omega^a eta^j (|j| <= m) here (own code, exact rationals, each checked to have norm
exactly 1), rebuilds the graph (edges = pairs whose difference is one of these vectors), checks with interval arithmetic
(mpmath iv, 60 digits) that every point is strictly inside the open disk D(c, R), c = t (cos phi0, sin phi0), and asks
fresh solvers for a 4-colouring with colour(0) != colour(v):
  pair q : v = (8/9, 0),                 phi0 = arcsin(9/16)                       (|v - sigma v| = 2 |v| sin phi0 = 1)
  pair yA: v = y_A (30 deg, |v| = (4/9)(sqrt11 - sqrt3)), phi0 = 30 deg - arcsin(1/(2|v|))
sigma = reflection in the line through 0 at angle phi0; c lies on that line, so sigma(D(c,R)) = D(c,R). If both solvers
say UNSAT (and drat-trim verifies the DRAT proof with --drat), X forces 0 ~ v, so X u sigma(X) is a non-4-colourable
unit-distance graph strictly inside D(c, R) (colour(v) = colour(0) = colour(sigma v) with |v - sigma v| = 1).
Usage: python -I verify_gadget_m.py POINTS --m 6 --pair yA --t 1/2 --R 6/5 [--solvers kissat404,cadical195] [--drat]
"""
import argparse, os, shutil, subprocess, sys, time
from fractions import Fraction as Fr


def mul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1 * a2 + 33 * b1 * b2 - 3 * c1 * c2 - 11 * d1 * d2, a1 * b2 + a2 * b1 - c1 * d2 - c2 * d1,
            a1 * c2 + a2 * c1 + 11 * (b1 * d2 + b2 * d1), a1 * d2 + a2 * d1 + 3 * (b1 * c2 + b2 * c1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("points"); ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--pair", choices=["q", "yA"], required=True); ap.add_argument("--t", required=True); ap.add_argument("--R", required=True)
    ap.add_argument("--solvers", default="kissat404,cadical195"); ap.add_argument("--drat", action="store_true"); ap.add_argument("--cnf", default=None)
    a = ap.parse_args(); t = Fr(a.t); R = Fr(a.R); m = a.m; DEN = 2 * 6 ** m
    say = lambda s: print(f"[{time.strftime('%H:%M:%S')}] {s}", flush=True)
    one = (Fr(1), Fr(0), Fr(0), Fr(0)); om = (Fr(1, 2), Fr(0), Fr(1, 2), Fr(0))
    eta = (Fr(0), Fr(1, 6), Fr(1, 6), Fr(0)); etai = (Fr(0), Fr(1, 6), Fr(-1, 6), Fr(0))
    U = set()
    for j in range(-m, m + 1):
        z = one
        for _ in range(abs(j)): z = mul(z, eta if j > 0 else etai)
        for _ in range(6):
            x0, x1, y3, y11 = z
            assert x0 * x0 + 33 * x1 * x1 + 3 * y3 * y3 + 11 * y11 * y11 == 1 and x0 * x1 + y3 * y11 == 0
            w = [x0 * DEN, x1 * DEN, y3 * DEN, y11 * DEN]; assert all(c.denominator == 1 for c in w)
            U.add((int(w[0]), 0, 0, int(w[1]), 0, int(w[2]), int(w[3]), 0))
            z = mul(z, om)
    U = sorted(U); assert len(U) == 6 * (2 * m + 1)
    Z8 = (0,) * 8
    V8 = (8 * DEN // 9, 0, 0, 0, 0, 0, 0, 0) if a.pair == "q" else (-2 * DEN // 3, 0, 0, 2 * DEN // 9, 0, -2 * DEN // 9, 2 * DEN // 9, 0)
    P = [tuple(int(v) for v in l.split()) for l in open(a.points) if l.strip() and not l.startswith("#")]
    assert len(set(P)) == len(P) and Z8 in P and V8 in P, "duplicate points, or the pair is missing"
    assert all(p[1] == p[2] == p[4] == p[7] == 0 for p in P)
    from mpmath import iv
    iv.dps = 60
    s3, s7, s11, s33 = iv.sqrt(3), iv.sqrt(7), iv.sqrt(11), iv.sqrt(33)
    if a.pair == "q":
        cphi, sphi = 5 * s7 / 16, iv.mpf(9) / 16
    else:
        ya = 4 * (s11 - s3) / 9; sa = 1 / (2 * ya); ca = iv.sqrt(1 - sa * sa)
        cphi, sphi = s3 / 2 * ca + sa / 2, ca / 2 - s3 / 2 * sa
    tq = iv.mpf(t.numerator) / t.denominator; Rq = iv.mpf(R.numerator) / R.denominator
    cx, cy = tq * cphi, tq * sphi
    worst = None
    for p in P:
        x = (p[0] + p[3] * s33) / DEN; y = (p[5] * s3 + p[6] * s11) / DEN
        g = (x - cx) ** 2 + (y - cy) ** 2 - Rq ** 2
        assert g.b < 0, f"point {p} is not certified inside the open disk"
        worst = g.b if worst is None or g.b > worst else worst
    say(f"{len(P)} points, all certified strictly inside D(c, R), pair {a.pair}, H_{m}, t = {t}, R = {R} (interval arithmetic, 60 digits; largest |p-c|^2 - R^2 = {float(worst):.3e})")
    idx = {p: i for i, p in enumerate(P)}
    E = [(i, j) for i, p in enumerate(P) for u in U for j in [idx.get(tuple(x + y for x, y in zip(p, u)))] if j is not None and j > i]
    v = lambda i, c: 4 * i + c + 1
    F = [[v(i, c) for c in range(4)] for i in range(len(P))] + [[-v(i, c), -v(j, c)] for i, j in E for c in range(4)]
    F += [[v(idx[Z8], 0)], [v(idx[V8], 1)]]
    say(f"graph: {len(P)} vertices, {len(E)} edges (exact unit distances along the {len(U)} directions); formula {4 * len(P)} variables, {len(F)} clauses")
    cnf = a.cnf or (os.path.splitext(a.points)[0] + "_verifym.cnf")
    with open(cnf, "w") as f:
        f.write(f"p cnf {4 * len(P)} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    from pysat.solvers import Solver
    out = []
    for name in [s for s in a.solvers.split(",") if s]:
        t0 = time.time()
        with Solver(name=name, bootstrap_with=F) as s:
            r = s.solve(); model = s.get_model() if r else None
        dt = time.time() - t0
        if r:
            ms = set(l for l in model if l > 0)
            col = [next(c for c in range(4) if v(i, c) in ms) for i in range(len(P))]
            bad = sum(1 for i, j in E if col[i] == col[j])
            say(f"RESULT {name}: SAT in {dt:.1f}s - separating colouring ({bad} monochromatic edges): NOT a forcing gadget")
        else:
            say(f"RESULT {name}: UNSAT in {dt:.1f}s - the gadget forces colour(0) = colour({a.pair})")
        out.append(f"{name}: {'SAT' if r else 'UNSAT'} {dt:.1f}s")
    if a.drat:
        proof = os.path.splitext(cnf)[0] + ".drat"; t0 = time.time()
        r = subprocess.run([shutil.which("cadical") or "cadical", "-q", cnf, proof], capture_output=True, text=True)
        say(f"cadical binary: exit {r.returncode} in {time.time() - t0:.1f}s; proof {os.path.getsize(proof) / 1e6:.1f} MB")
        if r.returncode == 20:
            t0 = time.time()
            d = subprocess.run([shutil.which("drat-trim") or "drat-trim", cnf, proof], capture_output=True, text=True)
            tail = [l for l in d.stdout.splitlines() if l.startswith("s ")]
            say(f"drat-trim: {tail[-1] if tail else d.stdout[-200:]} in {time.time() - t0:.1f}s")
            out.append(f"drat-trim {tail[-1] if tail else '?'}")
    say("SUMMARY " + "; ".join(out) + f"; formula {cnf}")


if __name__ == "__main__":
    main()
