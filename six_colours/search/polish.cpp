// polish in out secs dl gm : junction steps + smooth optimisation (env LAM THR SUB OVER TENS)
#include "corner.hpp"
static double en(const char *k, double d) {
    const char *s = getenv(k);
    return s ? atof(s) : d;
}
int main(int ac, char **av) {
    LAM = en("LAM", 0);
    SUB = en("SUB", .0025);
    THR = (int)en("THR", 1);
    OVER = en("OVER", 1000);
    TENS = en("TENS", 3e-10);
    MARG = en("MARG", .02);
    GROW = en("GROW", 1.3);
    double secs = atof(av[3]), dl = atof(av[4]), gm = atof(av[5]);
    bool verb = en("VERB", 0) > 0, FLIP = en("FLIP", 0) > 0;
    Foam F;
    if (!loadMap(av[1], F))
        return 1;
    auto t0 = chrono::steady_clock::now();
    auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    double cl, bl, J = valueOf(F, &cl, &bl);
    printf("start J %.6e clash %.6e blank %.4e\n", J, cl, bl);
    double last = J;
    for (int r = 0; el() < secs; r++) {
        int acc = 0, tried = 0;
        double J0 = J;
        for (size_t v = 0; v < F.vt.size() && el() < secs; v++)
            if (!F.vt[v]) {
                double in[4] = {0, 0, 0, 0};
                Foam T = F;
                bool done = false;
                for (double reach : {.03, .01, .003}) {
                    T = F;
                    if (!junction(T, v, .02, reach, in)) {
                        if (reach == .03 && verb)
                            printf("   junction %zu (%.4f,%.4f): move %.5f imbalance %.4f -> %.1e no\n", v, F.x[v],
                                   F.y[v], in[0], in[1], in[2]);
                        continue;
                    }
                    tried++;
                    double q = valueOf(T);
                    bool ok = T.check() && crossing(T) < 1e-6 && q < J - 1e-12 && q > 0;
                    if (verb)
                        printf("   junction %zu (%.4f,%.4f): move %.5f imbalance %.4f arc %.4f reach %.3f dJ %.3e %s\n",
                               v, F.x[v], F.y[v], in[0], in[1], in[3], reach, q - J, ok ? "taken" : "");
                    if (ok) {
                        F = T;
                        J = q;
                        acc++;
                        done = true;
                        break;
                    }
                }
                (void)done;
            }
        int fl = 0;
        if (FLIP)
            for (int e = 0; e < F.ne(); e++)
                if (!F.dead[e] && F.len(e) < .02) {
                    Foam T = F;
                    if (!flip(T, e) || !T.check())
                        continue;
                    int a = T.org[2 * e], b = T.org[2 * e + 1];
                    adapt(T, dl, gm, GROW);
                    for (int z = 0; z < 3; z++) {
                        junction(T, a, .02, .01);
                        junction(T, b, .02, .01);
                    }
                    for (int k = 0; k < 2; k++) {
                        RHO = k ? .004 : .02;
                        adapt(T, dl, gm, GROW);
                        Soft S;
                        vector<double> v;
                        S.build(T, v);
                        int used;
                        soften(S, v, 60, .004, 1e-6, used);
                        S.back(T, v);
                    }
                    double q = valueOf(T);
                    if (verb)
                        printf("   flip of side %d (%.4f,%.4f) length %.4f: dJ %.3e\n", e, F.x[F.org[2 * e]],
                               F.y[F.org[2 * e]], F.len(e), q - J);
                    if (T.check() && crossing(T) < 1e-6 && q < J * (1 - 1e-5) && q > 0)
                        F = T, J = q, fl++;
                }
        double J1 = J;
        Foam B = F;
        for (int k = 0; k < 2; k++) {
            RHO = k ? .004 : .04;
            adapt(F, dl, gm, GROW);
            Soft S;
            vector<double> v;
            S.build(F, v);
            int used;
            soften(S, v, 250, min(MARG * .4, RHO), 1e-7, used);
            S.back(F, v);
        }
        double q = valueOf(F, &cl, &bl), cr = crossing(F);
        if (!(q < J1 * 1.002) || q <= 0) {
            F = B;
            q = J1;
        }
        J = q;
        printf("round %d: junctions tried %d taken %d flips %d J %.6e -> %.6e, smooth -> %.6e (1/J %.0f) clash %.6e "
               "blank %.4e cross %.1e cell %.6f %.6f %.6f %.6f  %.0fs\n",
               r, tried, acc, fl, J0, J1, J, 1 / J, cl, bl, cr, F.G[0], F.G[1], F.G[2], F.G[3], el());
        fflush(stdout);
        saveMap(av[2], F, J);
        if (fabs(last - J) < 2e-5 * J && r > 2)
            break;
        last = J;
    }
}
