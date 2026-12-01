"""
Symmetric half-plane window test for a denser gadget nHm: open nHm (all sums of n points of Hm strictly inside the unit
circle, file from tools/full_open_gadget.py) plus the circle points (spokes of Hm) in the open half-plane centred at
angle U. Does it force (0,0) and (8/9,0) to share a colour?

Why U = theta/2 (or theta/2 + 180), theta = 2 arcsin(9/16): the shift argument needs a forcing set S1 in an open
half-plane H_U and a forcing set S2 in rot_{-theta}(H_U). For U = theta/2 that second half-plane is the mirror image of
H_U in the x-axis, a symmetry of nHm that fixes the pair, so ONE solve decides it: if this set forces, copy 1 (open nHm +
S1) and copy 2 (the theta-rotation of open nHm + mirror(S1)) have all their circle points in H_U, the far points are 1
apart, and a small shift of the centre into H_U puts the non-4-colourable union strictly inside a disk of radius < 1.

Edges: p + s for every spoke s (the spokes of Hm are the unit vectors of nHm; tools/edge_complete_check.py and
tools/check_mono_colouring.py verified this for 4H4, 4H5, 4H6). A missing edge could only weaken the formula, so an UNSAT
answer stays valid; a SAT answer is re-checked on the COMPLETE unit-distance graph by tools/check_mono_colouring.py.
(0,0) gets colour 0, (8/9,0) colour 1; --wban also bans colour 3 at one neighbour of (8/9,0) (sound: swap colours 2, 3).
Usage: python -I tools/window_gadget.py OPEN.txt m U OUTDIR NAME SOLVER [--wban]     (U: degrees, or theta/2, theta/2+180)
"""
import argparse, math, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
os.environ["MQPR"] = "3,5,11"
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "data", "polymath_4h4"))
import build
import monopair as M


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("open"); ap.add_argument("m", type=int); ap.add_argument("u")
    ap.add_argument("out"); ap.add_argument("name"); ap.add_argument("solver"); ap.add_argument("--wban", action="store_true")
    ap.add_argument("--build-only", action="store_true")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    th = 2 * math.degrees(math.asin(9 / 16))
    U = {"theta/2": th / 2, "theta/2+180": th / 2 + 180}.get(a.u)
    U = float(a.u) if U is None else U
    head = [l for l in open(a.open) if l.startswith("#")]
    den = int(re.search(r"\)\s*/\s*(\d+)", "".join(head)).group(1))
    O = [tuple(map(int, l.split())) for l in open(a.open) if l.strip() and not l.startswith("#")]
    B, bden = build.Gm('H', a.m)
    assert bden == den, (bden, den)
    keep = [0, 1, 4, 5]
    H = sorted({tuple(z[0][k] for k in keep) + tuple(z[1][k] for k in keep) for z in B})
    M.DEN = den; D2 = den * den
    SP = [h for h in H if M.sq_norm_num(h) == [D2, 0, 0, 0]]
    s = [1, math.sqrt(3), math.sqrt(11), math.sqrt(33)]
    flt = lambda p: (sum(x * y for x, y in zip(p[:4], s)) / den, sum(x * y for x, y in zip(p[4:], s)) / den)
    ang = {c: math.degrees(math.atan2(flt(c)[1], flt(c)[0])) % 360 for c in SP}
    off = {c: abs(((ang[c] - U + 180) % 360) - 180) for c in SP}
    S = sorted((c for c in SP if off[c] < 90), key=lambda c: ang[c])
    margin = min(abs(off[c] - 90) for c in SP)
    assert margin > 1e-6, "a circle point lies on the window boundary"
    idx = {p: i for i, p in enumerate(O)}
    assert all(c not in idx for c in SP)
    Z0, Z1 = idx[(0,) * 8], idx[(den * 8 // 9, 0, 0, 0, 0, 0, 0, 0)]
    assert den * 8 % 9 == 0
    n = len(O); cidx = {c: n + k for k, c in enumerate(S)}; m = n + len(S)
    add = lambda p, q: tuple(x + y for x, y in zip(p, q))
    E = set()
    for i, p in enumerate(O):
        for u in SP:
            j = idx.get(add(p, u))
            if j is not None and j > i:
                E.add((i, j))
    for c in S:
        for u in SP:
            j = idx.get(add(c, u))
            if j is not None:
                E.add((j, cidx[c]))
        for d in S:
            if cidx[d] > cidx[c] and M.sq_norm_num(tuple(x - y for x, y in zip(c, d))) == [D2, 0, 0, 0]:
                E.add((cidx[c], cidx[d]))
    E = sorted(E)
    F = [[4 * v + x + 1 for x in range(4)] for v in range(m)] + [[-(4 * u + x + 1), -(4 * v + x + 1)] for u, v in E for x in range(4)]
    F += [[4 * Z0 + 1], [4 * Z1 + 2]]
    note = ""
    if a.wban:
        w = next(v if u == Z1 else u for u, v in E if Z1 in (u, v))
        F.append([-(4 * w + 4)]); note = f"; colour 3 banned at vertex {w} (a neighbour of (8/9,0))"
    cnf, pts = os.path.join(a.out, a.name + ".cnf"), os.path.join(a.out, a.name + "_points.txt")
    with open(cnf, "w") as f:
        f.write(f"p cnf {4 * m} {len(F)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in F))
    with open(pts, "w") as f:
        f.write(f"# open {a.open.split('/')[-1]} plus the {len(S)} circle points in the open half-plane centred at {U:.4f} deg\n")
        f.write(f"# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/{den}\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in O + S))
    print(f"{time.strftime('%H:%M')} {a.name}: {n} open points + {len(S)} of {len(SP)} circle points (window centre {U:.4f} deg, "
          f"boundary margin {margin:.3f} deg; angles {', '.join(f'{ang[c]:.1f}' for c in S)}); {len(E)} edges, {len(F)} clauses{note}",
          flush=True)
    if a.build_only:
        return
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "solve_cnf.py"), cnf, a.solver],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(r.strip(), flush=True)
    if "UNSATISFIABLE" in r:
        print(f"{time.strftime('%H:%M')} RESULT: {a.name}: FORCED according to {a.solver} (UNSAT) - confirm with the other solver ({time.time() - t0:.0f}s)", flush=True)
        return
    if "SATISFIABLE" not in r:
        print(f"{time.strftime('%H:%M')} RESULT: {a.name}: solver FAILED (no answer) ({time.time() - t0:.0f}s)", flush=True)
        return
    true = set(int(x) for x in open(cnf[:-4] + f"_{a.solver}.model").read().split() if int(x) > 0)
    col = [next(x for x in range(4) if 4 * v + x + 1 in true) for v in range(m)]
    cf = os.path.join(a.out, a.name + f"_{a.solver}_colouring.txt")
    open(cf, "w").write("".join(f"{x}\n" for x in col))
    v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), pts, cf, "--pair"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(v.strip()[-600:], flush=True)
    ok = "ALL CHECKS PASSED" in v
    print(f"{time.strftime('%H:%M')} RESULT: {a.name}: " + ("NOT forced (colouring verified on the complete graph)" if ok
          else "colouring FAILED the complete-graph check") + f" ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
