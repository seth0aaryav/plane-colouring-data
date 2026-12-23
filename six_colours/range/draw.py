"""draw.py family.fam out.png [d] : picture of the colouring for one d"""

import sys, numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

t = open(sys.argv[1]).read().split()
i = 0
L = []
while i < len(t):
    N = int(t[i])
    h = [int(x) / N for x in t[i + 1 : i + 7]]
    n = int(t[i + 7])
    i += 8
    T = []
    for _ in range(n):
        c, m = int(t[i]), int(t[i + 1])
        T.append((c, np.array([int(x) / N for x in t[i + 2 : i + 2 + 4 * m]]).reshape(m, 4)))
        i += 2 + 4 * m
    L.append((h, T))
d = float(sys.argv[3]) if len(sys.argv) > 3 else min(l[0][0] for l in L)
h, T = [l for l in L if l[0][0] - 1e-12 <= d <= l[0][1] + 1e-12][0]
s = (d - h[0]) / (h[1] - h[0])
U, V = np.array(h[2:4]), np.array(h[4:6])
cs = {1: "#8fb8de", 2: "#f7c59f", 3: "#a8d5a2", 4: "#cdb4db", 5: "#ffe8a3", 6: "#d1495b"}
fig, ax = plt.subplots(figsize=(10, 10))
S = 2.1
for c, q in T:
    p = (1 - s) * q[:, :2] + s * q[:, 2:]
    for a in range(-4, 5):
        for b in range(-4, 5):
            z = p + a * U + b * V
            if abs(z.mean(0)).max() < S + 0.7:
                ax.add_patch(Polygon(z, fc=cs[c], ec="#333333", lw=0.8))
ax.plot([-S + 0.15, -S + 1.15], [-S + 0.12] * 2, "k-", lw=3)
ax.text(-S + 0.65, -S + 0.17, "distance 1", ha="center", fontsize=12)
ax.plot([S - 0.15 - d, S - 0.15], [-S + 0.12] * 2, "-", color="#7a0019", lw=3)
ax.text(S - 0.15 - d / 2, -S + 0.17, "d = %.5f" % d, ha="center", fontsize=12)
ax.set_xlim(-S, S)
ax.set_ylim(-S, S)
ax.set_aspect("equal")
ax.axis("off")
fig.savefig(sys.argv[2], dpi=80, bbox_inches="tight")
