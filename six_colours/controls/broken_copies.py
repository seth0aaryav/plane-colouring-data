"""broken_copies.py file.six checker : damaged copies of a tiling. The checker (the compiled clash_intervals.cpp) has to
refuse every copy that is no tiling any more, and has to report a much larger clash rate where only colours changed."""

import sys, os, re, subprocess, tempfile
from sixlib import *

D, U, W, pm, T0 = load(sys.argv[1])
CK = os.path.abspath(sys.argv[2])
DIR = tempfile.mkdtemp() + "/"
bad = 0
made = 0


def cp():
    return [(c, list(p)) for c, p in T0]


OK = ("c03b", "c16")  # still tilings with nearly the same clash rate
REC = ("c02", "c10", "c11", "c12")  # still tilings, but other colours, a blank tile or another unit


def out(name, T, U_=U, W_=W, pm_=pm, D_=D):
    global bad, made
    f = DIR + name + ".six"
    save(f, D_, U_, W_, pm_, T)
    r = subprocess.run([CK, f, "1e-15", "4"], capture_output=True, text=True)
    o = r.stdout + r.stderr
    m = re.search(r"clash between (\S+) and (\S+)", o)
    refused = m is None
    k = name.split("_")[0]
    made += 1
    want = "same rate" if k in OK else "other rate" if k.startswith(REC) else "refused"
    got = "refused" if refused else "same rate" if abs(float(m.group(2)) / BASE - 1) < 1e-3 else "other rate"
    bad += got != want
    print(
        "%-36s expected %-10s got %-10s %s"
        % (
            name,
            want,
            got,
            (
                o.strip().split("\n")[-1][:70]
                if refused
                else "clash <= " + m.group(2) + (" and a blank share" if "c11" == k else "")
            ),
        ),
        flush=True,
    )


o = subprocess.run([CK, sys.argv[1], "1e-15", "4"], capture_output=True, text=True).stdout
BASE = float(re.search(r"clash between (\S+) and (\S+)", o).group(2))
print("the tiling itself: clash <= %.9e" % BASE)
# 1 one tile shifted by one unit
T = cp()
c, p = T[3]
T[3] = (c, [(x + 1, y) for x, y in p])
out("c01_tile_shift1", T)
# 1b a single corner shifted by one unit (one tile only)
T = cp()
c, p = T[3]
p[100] = (p[100][0] + 1, p[100][1])
out("c01b_corner_shift1", T)
# 2 one colour changed (to a colour of a neighbour) ; and to another one
T = cp()
T[0] = (3, T[0][1])
out("c02_colour_1to3", T)
T = cp()
T[0] = (0, T[0][1])
out("c02b_colour_1to0", T)
T = cp()
T[0] = (T[11][0], T[0][1])
T[11] = (1 if T0[0][0] != 1 else 2, T[11][1])
out("c02c_colour_swap", T)
# 3 one corner dropped
T = cp()
c, p = T[5]
del p[57]
out("c03_corner_dropped", T)
# 3b the same corner dropped consistently from all tiles that have it (a valid, slightly different tiling)
T = cp()
v = T[5][1][57]
det = U[0] * W[1] - U[1] * W[0]


def red(s):
    al = (s[0] * W[1] - s[1] * W[0]) // det
    be = (U[0] * s[1] - U[1] * s[0]) // det
    return (s[0] - al * U[0] - be * W[0], s[1] - al * U[1] - be * W[1])


rv = red(v)
cnt = 0
for k, (c, p) in enumerate(T):
    q = [z for z in p if red(z) != rv]
    cnt += len(p) - len(q)
    T[k] = (c, q)
print("consistent drop removed", cnt, "corners")
out("c03b_corner_dropped_consistently", T)
# 4 a tile duplicated
T = cp()
T.append(T[2])
out("c04_tile_duplicated", T)
# 4b every tile duplicated
T = cp()
T = T + cp()
out("c04b_all_duplicated", T)
# 4c all duplicated and cell doubled along U
T = cp()
T = T + cp()
out("c04c_all_duplicated_cell_doubled", T, U_=(2 * U[0], 2 * U[1]))
# 5 orientation reversed (one tile / all tiles)
T = cp()
c, p = T[7]
T[7] = (c, p[::-1])
out("c05_one_reversed", T)
T = [(c, p[::-1]) for c, p in cp()]
out("c05b_all_reversed", T)
# 6 a period vector changed
out("c06_Ux_plus1", cp(), U_=(U[0] + 1, U[1]))
out("c06b_Wy_plus1", cp(), W_=(W[0], W[1] + 1))
out("c06c_U_doubled", cp(), U_=(2 * U[0], 2 * U[1]))
out("c06d_UW_swapped", cp(), U_=W, W_=U)
out("c06e_W_minus", cp(), W_=(-W[0], -W[1]))
# 7 two tiles overlapping in a thin sliver: one corner of one tile pushed into its neighbour by 1e-4 (others unchanged)
T = cp()
c, p = T[0]
i = 200
x, y = p[i]
cx = sum(a for a, b in p) / len(p)
cy = sum(b for a, b in p) / len(p)
n = math.hypot(x - cx, y - cy)
d = int(1e-4 * D)
p[i] = (x + int((x - cx) / n * d), y + int((y - cy) / n * d))
out("c07_sliver_overlap", T)
# 8 a tile moved by 1e-4 so that it overlaps its neighbour
T = cp()
c, p = T[9]
d = int(1e-4 * D)
T[9] = (c, [(x + d, y) for x, y in p])
out("c08_tile_moved_1e-4", T)
# 9 extra consistent controls: an extra corner on one side of one tile only (T junction)
T = cp()
c, p = T[4]
a, b = p[10], p[11]
p.insert(11, ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2))
out("c09_T_junction", T)
# 10 PERM changed (valid tiling, different colouring along W)
out("c10_perm_shift", cp(), pm_=[1, 2, 3, 4, 5, 0])
out("c10b_perm_swap01", cp(), pm_=[1, 0, 2, 3, 4, 5])
# 11 a tile made blank
T = cp()
T[6] = (-1, T[6][1])
out("c11_one_blank", T)
# 12 unit changed (D doubled: everything half size)
out("c12_D_doubled", cp(), D_=2 * D)
# 13 a zero-area spike added to one tile (corner, far point, back)
T = cp()
c, p = T[1]
a = p[50]
p.insert(51, (a[0] + 1000, a[1] + 777))
p.insert(52, a)
out("c13_spike", T)
# 14 a tile replaced by its mirror image
T = cp()
c, p = T[8]
mx = max(x for x, y in p) + min(x for x, y in p)
T[8] = (c, [(mx - x, y) for x, y in p][::-1])
out("c14_tile_mirrored", T)
# 15 a tile removed
T = cp()
del T[4]
out("c15_tile_removed", T)
# 16 a tile split in two along a chord (valid tiling, same colouring) -> must give the same bound as p1
T = cp()
c, p = T[2]
m = len(p)
i, j = 20, 220
A = p[i : j + 1]
B = p[j:] + p[: i + 1]
T[2] = (c, A)
T.append((c, B))
out("c16_tile_split_same_colour", T)
print("%d copies, %d not as expected" % (made, bad))
sys.exit(bad > 0)
