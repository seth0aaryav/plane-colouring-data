import sys, time, numpy as np
from soft import *

w, H, d0 = prof.w, prof.H, prof.d0
Bf = lambda x: np.interp(x, prof.B[:, 0], prof.B[:, 1])
Ff = lambda x: np.interp(x, prof.F[:, 0], prof.F[:, 1])
for lam in [float(a) for a in sys.argv[1:]]:
    t = time.time()
    m = Model(w, d0, lam if lam > 0 else None)
    z = m.start(Bf, Ff, H)
    z, r = m.solve(z, 1500)
    c, bl, pt = m.last
    print(
        "lam %g : J %.5e  1/J %.0f  blank %.4e  conf %.4e  lam*conf %.3e parts %s  H %.6f  its %d %.0fs %s"
        % (
            lam,
            bl + lam * c if lam > 0 else c,
            1 / (bl + lam * c) if lam > 0 else 1 / c,
            bl,
            c,
            lam * c,
            np.array2string(pt, precision=2),
            z[-1],
            r.nit,
            time.time() - t,
            r.message,
        ),
        flush=True,
    )
    np.save("z_lam%g.npy" % lam, z)
