"""dump.py lam w d0 out : solve the row model finely and write the walls"""

import sys, numpy as np
from soft import *

lam, w, d0 = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
sc = w / prof.w
Bf = lambda x: np.interp(np.clip(x / sc, 0, prof.w), prof.B[:, 0], prof.B[:, 1])
Ff = lambda x: np.interp(np.clip(x / sc, 0, prof.w), prof.F[:, 0], prof.F[:, 1])
m = Model(w, d0, lam if lam > 0 else None, 2e-4, 0.01, 8000)
z = m.start(Bf, Ff, prof.H)
z, r = m.solve(z, 3000)
B, F, H, g, gw = m.unpack(z)
v = conf(m.xb, B, m.xf, F, w, H, d0, 40000)
a = m.tw(m.xb) @ (-B) + m.tw(m.xf) @ F
print(
    "model: conf %.5e parts %s blank %.5e  H %.8f points %d %d" % (v[0], v[4], 1 - 2 * a / (w * H), H, len(B), len(F)),
    r.message,
)
with open(sys.argv[4], "w") as o:
    o.write("%.15f %.15f %.15f %d %d\n" % (w, H, d0, len(B), len(F)))
    [o.write("%.15f %.15f\n" % q) for q in zip(m.xb, B)]
    [o.write("%.15f %.15f\n" % q) for q in zip(m.xf, F)]
np.savez(sys.argv[4] + ".npz", xb=m.xb, B=B, xf=m.xf, F=F, w=w, H=H, d0=d0, lam=lam)
