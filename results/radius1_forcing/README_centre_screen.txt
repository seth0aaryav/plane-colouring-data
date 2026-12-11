Radius-1 pool: nothing is forced at the centre (11 December 2026)
==================================================================

Rotation lemma at the centre
----------------------------
Let X be a finite point set inside an open disk D(p, R) with R < 1 that contains the centre p, and suppose X FORCES p and q
(they get the same colour in every proper 4-colouring of X) with 1/2 <= |pq| = d < 1. Let rho be the rotation about p by the angle
2 arcsin(1/(2d)). It fixes p and maps D(p, R) to itself, and |q rho(q)| = 2d sin(arcsin(1/(2d))) = 1. In a proper 4-colouring of
X u rho(X), q and rho(q) would both have the colour of p while being at distance 1. So X u rho(X) would be a 5-chromatic
unit-distance graph inside a disk of radius R < 1.

Screen
------
For each of the 77 points p of radius1_pool_points.txt within 0.08 of (-0.034741665, -0.013295679) (the centre of the pool's
smallest enclosing circle, to 9 decimals), X_p = the pool points at distance < 0.99999 from p (10,282 to 10,680 points).
Colourings: the 12 radius1_separating_*.txt files and radius1_colouring_extra_1..6.txt (18 proper 4-colourings of the pool, each
checked on all 65,759 exact unit edges), restricted to X_p. A single Kempe swap (exchanging colours a and b on one connected
component of the subgraph induced by those two colours) keeps a colouring proper. So two points of X_p can only be forced if, in
every colouring, they have the same colour and lie in the same component for every colour pair containing that colour.

Result (negative)
-----------------
For all 77 centres p, the class of p under this refinement is {p} alone. So every other point of X_p (at any distance) is given a
different colour from p by one of the 18 colourings or by a single Kempe swap of one of them. No point of the pool near its centre
is forced to share a colour with anything, and the rotation lemma cannot be applied to the pool as it is.

Check (from the repository root; Python with numpy and scipy)
-------------------------------------------------------------
import sys, glob; sys.path.insert(0, "tools"); import udg, numpy as np
from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
D = "results/radius1_forcing"; A = np.asarray(udg.load_points(D + "/radius1_pool_points.txt")); X = udg.to_float(A)
E = np.array(udg.unit_edges(A)); n = len(A)
cols = [np.array([int(x) for l in open(f) if not l.startswith("#") for x in l.split()])
        for f in sorted(glob.glob(D + "/radius1_separating_*.txt")) + sorted(glob.glob(D + "/radius1_colouring_extra_*.txt"))]
assert len(cols) == 18 and all(not (c[E[:, 0]] == c[E[:, 1]]).any() for c in cols)
def refine(lab, key): return np.unique(lab * (int(key.max()) + 1) + key, return_inverse=True)[1]
t = np.array([-0.034741665, -0.013295679]); centres = np.where(np.linalg.norm(X - t, axis=1) < 0.08)[0]; print(len(centres))
for p in centres:
    keep = np.where(np.linalg.norm(X - X[p], axis=1) < 0.99999)[0]; pos = -np.ones(n, dtype=int); pos[keep] = np.arange(len(keep))
    Ek = pos[E[(pos[E[:, 0]] >= 0) & (pos[E[:, 1]] >= 0)]]; m = len(keep); lab = np.zeros(m, dtype=int)
    for c in cols:
        ck = c[keep]; lab = refine(lab, ck)
        for a in range(4):
            for b in range(a + 1, 4):
                ab = (ck == a) | (ck == b); e = Ek[ab[Ek[:, 0]] & ab[Ek[:, 1]]]
                comp = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(m, m)), directed=False)[1]
                lab = refine(lab, np.where(ab, comp + 1, 0))
    assert (lab == lab[pos[p]]).sum() == 1, p
print("all centres: class {p} alone")
