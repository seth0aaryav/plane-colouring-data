# prof.py : Levy Ezra's pattern as two walls (base B, wave F), read from ezra_pc6.csv
import numpy as np

L = [l.strip().split(",") for l in open("ezra_pc6.csv")]
K = np.array([(int(a), int(b)) for a, b in [l for l in L if len(l) == 2 and l[0].strip().isdigit()]], float) / 1e12
B = K[:27]
F = K[27:]
w = 0.500000000002
H = 1.843689543565
d0 = 0.021565535028
h = w / 2
b = lambda x: np.interp(np.mod(x, w), B[:, 0], B[:, 1])
f = lambda x: np.interp(np.mod(x, w), F[:, 0], F[:, 1])
if __name__ == "__main__":
    n = 2000000
    x = (np.arange(n) + 0.5) / n * w
    g1 = b(x) + b(d0 - x)
    g2 = H - f(x + h) - f(x)
    print(
        "base gap area %.4e  wave gap area %.4e  of cell %.4e -> blank %.5e + %.5e"
        % (g1.mean() * w, g2.mean() * w, w * H, g1.mean() / H, g2.mean() / H)
    )
    for name, g in (("base", g1), ("wave", g2)):
        on = g > 1e-9
        d = np.diff(on.astype(int))
        s = list(x[1:][d == 1])
        e = list(x[1:][d == -1])
        print(
            name,
            "open from",
            np.round(s, 5),
            "to",
            np.round(e, 5),
            "largest height %.6f at %.5f" % (g.max(), x[g.argmax()]),
            "smallest %.2e" % g.min(),
        )
    for a, c in ((-0.045, 0.065),):
        t = np.linspace(a, c, 45)
        print("base")
        print(" ".join("%.4f:%.5f" % (u, b(u) + b(d0 - u)) for u in t))
    t = np.linspace(0, 0.5, 51)
    print("wave")
    print(" ".join("%.3f:%.6f" % (u, H - f(u + h) - f(u)) for u in t))
    t = np.linspace(-0.012, 0.012, 41)
    print("wave near 0")
    print(" ".join("%.4f:%.6f" % (u, H - f(u + h) - f(u)) for u in t))
