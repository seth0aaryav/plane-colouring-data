"""
Double the family of verified separating colourings for free: the reflection R(x, y) = (x, -y) maps open 4H4 onto itself
and fixes (0,0) and (8/9,0), so for every verified colouring c of open 4H4 + A, c'(p) = c(R(p)) is a separating colouring
of open 4H4 + R(A). Each mirrored extension is written as runs/mono/hitting_all/ext_fcM<name>_* and re-checked on the
COMPLETE unit-distance graph by tools/check_mono_colouring.py; only then does it get its ".ok" marker (which is what lets
the far_ladder climbs use it). Existing files are never overwritten.
Usage: python -I tools/mirror_family.py
"""
import glob, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import pair_cegar as PC

O = PC.O; n = len(O); idx = {p: i for i, p in enumerate(O)}
R = lambda p: tuple(p[:4]) + tuple(-x for x in p[4:])
perm = [idx[R(p)] for p in O]                          # R maps the open gadget onto itself
assert sorted(perm) == list(range(n))
hd = os.path.join(ROOT, "runs/mono/hitting_all"); made = 0
for cf in sorted(glob.glob(os.path.join(hd, "ext_*_colouring.txt"))):
    name = os.path.basename(cf)[4:-len("_colouring.txt")]
    if name.startswith("fcM") or ("fc" in name[:2] and not os.path.exists(cf + ".ok")):
        continue                                       # only mirror verified originals
    out_p = os.path.join(hd, f"ext_fcM{name}_points.txt"); out_c = out_p.replace("_points", "_colouring")
    if os.path.exists(out_c):
        continue
    P = [tuple(map(int, l.split())) for l in open(cf.replace("_colouring", "_points")) if l.strip() and not l.startswith("#")]
    col = [int(x) for x in open(cf).read().split()]
    assert P[:n] == O and len(col) == len(P)
    A = P[n:]
    newcol = [col[perm[i]] for i in range(n)] + [col[n + k] for k in range(len(A))]
    with open(out_p, "w") as f:
        f.write(f"# mirror image (y -> -y) of ext_{name}: open 4H4 plus {len(A)} circle points\n# x=(x1+x3*sqrt3+x11*sqrt11+x33*sqrt33)/2592\n")
        f.write("".join(" ".join(map(str, p)) + "\n" for p in O + [R(a) for a in A]))
    open(out_c, "w").write("".join(f"{x}\n" for x in newcol))
    v = subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_mono_colouring.py"), out_p, out_c, "--pair"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    if "ALL CHECKS PASSED" in v:
        open(out_c + ".ok", "w").write(v[-400:]); made += 1
        print(f"ext_fcM{name}: verified ({len(A)} circle points)", flush=True)
    else:
        print(f"ext_fcM{name}: FAILED the complete-graph check - not marked", flush=True)
print(f"done: {made} mirrored colourings verified and marked", flush=True)
