import sys, time, numpy as np
from soft import *
from scipy.optimize import minimize as mini

w, H, d0 = prof.w, prof.H, prof.d0
Bf = lambda x: np.interp(x, prof.B[:, 0], prof.B[:, 1])
Ff = lambda x: np.interp(x, prof.F[:, 0], prof.F[:, 1])
lam = float(sys.argv[1])
best = [9]


def val(p, fine=4e-4, big=0.02, it=600):
    ww, dd = w + p[0] * 1e-3, d0 + p[1] * 1e-3
    if dd <= 0.004:
        return 9
    m = Model(ww, dd, lam if lam > 0 else None, fine, big, 3000)
    sc = ww / w
    z = m.start(lambda x: Bf(np.clip(x / sc, 0, w)), lambda x: Ff(np.clip(x / sc, 0, w)), H)
    z, r = m.solve(z, it)
    c, bl, pt = m.last
    J = bl + lam * c if lam > 0 else c
    if J < best[0]:
        best[:] = [J]
        print(
            "w %.6f d0 %.5f J %.5e 1/J %.0f blank %.3e conf %.3e parts %s"
            % (ww, dd, J, 1 / J, bl, c, np.array2string(pt, precision=2)),
            flush=True,
        )
    return J * 1e6


t = time.time()
val([0, 0])
for q in ([-1, 0], [1, 0], [-0.3, 0], [0.3, 0], [0, 3], [0, -3]):
    print(q, "%.4f" % val(q), flush=True)
r = mini(
    val,
    [0, 0],
    method="Nelder-Mead",
    options=dict(initial_simplex=[[0, 0], [-0.4, 0], [0, 2.0]], maxfev=45, xatol=1e-3, fatol=1e-5),
)
print(r.x, r.fun, "%.0fs" % (time.time() - t))
