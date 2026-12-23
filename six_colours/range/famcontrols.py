"""famcontrols.py file.fam : broken copies of a good family; famcheck.py has to refuse every one of them (each is broken in a way that certainly violates the claim)"""

import sys, copy
from famcheck import read, piece

L = read(sys.argv[1])
P = L[0]
N, d1, d2, U, V, T = P
n = bad = 0


def t(name, Q):
    global n, bad
    e, i = piece(Q)
    n += 1
    bad += e is None
    print(("refused " if e else "ACCEPTED ") + name + " | " + str(e))


e, i = piece(P)
print("good one:", "accepted" if e is None else e)
assert e is None


def mk(**k):
    d = dict(N=N, d1=d1, d2=d2, U=U, V=V, T=copy.deepcopy(T))
    d.update(k)
    return (d["N"], d["d1"], d["d2"], d["U"], d["V"], d["T"])


six = [k for k, (c, _) in enumerate(T) if c == 6]
big = [k for k, (c, _) in enumerate(T) if c < 6]
t("d one unit too small at the lower end", mk(d1=d1 - 2))
t("d one unit too large at the lower end", mk(d1=d1 + 2))
t("d one unit too small at the upper end", mk(d2=d2 - 2))
t("d one unit too large at the upper end", mk(d2=d2 + 2))
t("unit distance one part in 10^20 longer", mk(N=N + 1))
t("unit distance one part in 10^20 shorter", mk(N=N - 1))
t("d fixed at the lower value while the spots grow", mk(d2=d1))
t("d fixed at the upper value", mk(d1=d2))
for a in big[1:]:
    Q = copy.deepcopy(T)
    Q[a] = (T[big[0]][0], Q[a][1])
    t("tile %d gets the colour of tile %d" % (a, big[0]), mk(T=Q))
Q = copy.deepcopy(T)
Q[six[0]] = (1, Q[six[0]][1])
t("a spot gets colour 1", mk(T=Q))
Q = copy.deepcopy(T)
Q[big[0]] = (6, Q[big[0]][1])
t("a big tile gets the sixth colour", mk(T=Q))
Q = copy.deepcopy(T)
Q.pop(six[1])
t("a spot is missing", mk(T=Q))
Q = copy.deepcopy(T)
Q.append(Q[six[1]])
t("a spot is there twice", mk(T=Q))
Q = copy.deepcopy(T)
x = Q[big[2]][1][3]
Q[big[2]][1][3] = (x[0] + 1, *x[1:])
t("one corner of one tile moved by one unit (start)", mk(T=Q))
Q = copy.deepcopy(T)
x = Q[big[2]][1][3]
Q[big[2]][1][3] = (*x[:3], x[3] + 1)
t("one corner of one tile moved by one unit (end)", mk(T=Q))
t("period one unit longer", mk(U=(U[0] + 1, U[1])))
t("period one unit higher", mk(V=(V[0], V[1] + 1)))
# a frame corner moved everywhere by one unit: neighbours still fit, areas still add up, only the distances are wrong
det = U[0] * V[1] - U[1] * V[0]


def key(q):
    a, b = (q[0] * V[1] - q[1] * V[0]) // det, (U[0] * q[1] - U[1] * q[0]) // det
    return (
        q[0] - a * U[0] - b * V[0],
        q[1] - a * U[1] - b * V[1],
        q[2] - a * U[0] - b * V[0],
        q[3] - a * U[1] - b * V[1],
    )


# corners that move with d: start and end differ by exactly half of d2-d1 and only sideways
H = (d2 - d1) // 2
fr = sorted({key(q) for _, p in T for q in p if abs(q[2] - q[0]) == H and q[3] == q[1]})
print(len(fr), "frame corners")
for k in fr:
    r = []
    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        Q = [(c, [(q[0] + dx, q[1] + dy, q[2] + dx, q[3] + dy) if key(q) == k else q for q in p]) for c, p in T]
        e, i = piece(mk(T=Q))
        n += 1
        bad += e is None
        r.append("refused" if e else "ACCEPTED")
    print("frame corner moved everywhere by one unit in four directions:", *r)
print("%d broken copies, %d accepted" % (n, bad))
sys.exit(bad > 0)
