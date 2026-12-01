"""
Orbit-law analysis (idea 63). The 54 circle points of open 4H4 form 9 hexagons at exact rotations k*phi (k = -4..4,
phi = arccos(sqrt(33)/6), so 2*phi = alpha = arccos(5/6), the Moser-spindle angle). This tool
 (1) reads every verified colouring (runs/mono/hitting_all/ext_*_colouring.txt; ext_fc* only with a .ok marker), takes
     its blocked circle points (those NOT in its verified extension) and checks the empirical ORBIT LAW: within each
     parity class of k, the blocked pair of hexagon k+2 is the blocked pair of hexagon k rotated by alpha + 120*s, with
     one s in {1, 2} for the whole class;
 (2) enumerates every blocked pattern the law allows (per class: a base pair - 3 antipodal or 6 at 120 deg - and s) and,
     for each target set (maximal arcs, half-plane windows), counts the patterns that leave the whole target unblocked.
A target with NO such pattern is one the law predicts to FORCE the pair. This is a heuristic ranking only - the law is
an observation about 71 colourings, not a theorem - and nothing here is a proof.
Usage: python -I tools/orbit_law.py [target files...]
"""
import glob, math, os, sys
from collections import defaultdict, Counter
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC

s3, s11, s33 = math.sqrt(3), math.sqrt(11), math.sqrt(33)
xy = lambda p: ((p[0] + p[1] * s3 + p[2] * s11 + p[3] * s33) / 2592, (p[4] + p[5] * s3 + p[6] * s11 + p[7] * s33) / 2592)
EA = {c: math.degrees(math.atan2(xy(c)[1], xy(c)[0])) % 360 for c in PC.SPOKES}
PHI = math.degrees(math.acos(s33 / 6)); ALPHA = 2 * PHI
kof = {c: next(k for k in range(-4, 5) if abs(((EA[c] - k * PHI + 30) % 60) - 30) < 1e-7) for c in PC.SPOKES}
HEX = defaultdict(list)
for c in PC.SPOKES:
    HEX[kof[c]].append(c)
for k in HEX:
    HEX[k].sort(key=lambda c: EA[c])
CLASSES = {"even": [-4, -2, 0, 2, 4], "odd": [-3, -1, 1, 3]}
near = lambda a: min(PC.SPOKES, key=lambda c: abs(((EA[c] - a + 180) % 360) - 180))


def rotate(pair, d):
    out = frozenset(near((EA[c] + d) % 360) for c in pair)
    assert all(abs(((EA[near((EA[c] + d) % 360)] - EA[c] - d + 180) % 360) - 180) < 1e-6 for c in pair)
    return out


def family():
    n = len(PC.O); fam = []
    for cf in sorted(glob.glob(os.path.join(ROOT, "runs/mono/hitting_all/ext_*_colouring.txt"))):
        if "/ext_fc" in cf and not os.path.exists(cf + ".ok"):
            continue
        P = [tuple(map(int, l.split())) for l in open(cf.replace("_colouring", "_points")) if l.strip() and not l.startswith("#")]
        A = set(P[n:]); fam.append((os.path.basename(cf)[4:-14], frozenset(c for c in PC.SPOKES if c not in A)))
    return fam


def law_of(blocked):
    """per class: (base pair at the first hexagon, s) if the orbit law holds for this blocked set, else None"""
    out = {}
    for cl, ks in CLASSES.items():
        base = frozenset(c for c in blocked if kof[c] == ks[0]); ok = []
        for s in (1, 2):
            cur, good = base, True
            for k in ks[1:]:
                cur = rotate(cur, ALPHA + 120 * s)
                if cur != frozenset(c for c in blocked if kof[c] == k):
                    good = False; break
            if good:
                ok.append(s)
        out[cl] = (base, tuple(ok)) if ok else None
    return out


def patterns():
    """every blocked set the law allows: per class a base pair (not 60 deg apart) and s"""
    per = {}
    for cl, ks in CLASSES.items():
        h = HEX[ks[0]]; pairs = [frozenset((h[i], h[(i + d) % 6])) for i in range(6) for d in (2, 3) if d == 2 or i < 3]
        opts = set()
        for b in pairs:
            for s in (1, 2):
                cur, allb = b, set(b)
                for k in ks[1:]:
                    cur = rotate(cur, ALPHA + 120 * s); allb |= cur
                opts.add(frozenset(allb))
        per[cl] = sorted(opts, key=lambda x: sorted(EA[c] for c in x))
    return per


def main():
    fam = family(); cnt = Counter(); bad = []
    for name, B in fam:
        L = law_of(B)
        if None in L.values():
            bad.append(name)
        else:
            cnt[tuple((cl, len(L[cl][0]) and round((EA[max(L[cl][0], key=lambda c: EA[c])] - EA[min(L[cl][0], key=lambda c: EA[c])]) % 360), L[cl][1]) for cl in CLASSES)] += 1
    print(f"orbit law: holds in {len(fam) - len(bad)} of {len(fam)} verified colourings" + (f"; FAILS in {bad}" if bad else ""))
    for key, v in cnt.most_common():
        print(f"  {v:3d} x " + "; ".join(f"{cl}: base pair {sep} deg apart, s={s}" for cl, sep, s in key))
    per = patterns(); allp = [e | o for e in per["even"] for o in per["odd"]]
    seen = {B for _, B in fam}
    print(f"law-allowed blocked sets: {len(per['even'])} (even class) x {len(per['odd'])} (odd class) = {len(allp)}; "
          f"{sum(1 for p in allp if p in seen)} of them occur among the verified colourings")
    for tf in sys.argv[1:] or [os.path.join(ROOT, "runs/mono/far_ladder_arcs.txt"), os.path.join(ROOT, "runs/mono/far_ladder_windows28.txt")]:
        print(f"--- targets in {os.path.relpath(tf, ROOT)}: number of law-allowed patterns leaving the whole target unblocked")
        for line in open(tf):
            if not line.strip():
                continue
            name, spec = line.split()[:2]
            S = {near(float(t)) for t in spec.split(",")}
            free = [p for p in allp if not (p & S)]
            occ = sum(1 for p in free if p in seen)
            print(f"  {name:10s} {len(S):2d} pts: {len(free):4d} patterns avoid it ({occ} of them seen)" + ("   <- LAW PREDICTS FORCED" if not free else ""))


if __name__ == "__main__":
    main()
