// free6 in.gmap out.gmap secs delta gmin : free-form optimisation (env LAM, SUB, THR, OVER, GROW)
#include "soft.hpp"
static double en(const char *k, double d) {
    const char *s = getenv(k);
    return s ? atof(s) : d;
}
int main(int ac, char **av) {
    LAM = en("LAM", 0);
    SUB = en("SUB", .0025);
    THR = (int)en("THR", 1);
    OVER = en("OVER", 1000);
    TENS = en("TENS", 1e-9);
    MARG = en("MARG", .02);
    RHO = en("RHO", .04);
    int CYC = (int)en("CYC", 0);
    GROW = en("GROW", 1.3);
    double secs = atof(av[3]), dl = atof(av[4]);
    GMIN = atof(av[5]);
    Foam F;
    if (!loadMap(av[1], F)) {
        printf("cannot load\n");
        return 1;
    }
    double FT = en("FT", 1e-7);
    auto t0 = chrono::steady_clock::now();
    auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    if (en("TEST", 0) > 0) {
        Soft S;
        vector<double> v;
        S.build(F, v);
        vector<double> g(v.size()), h(v.size()), w = v;
        for (double &q : v)
            q = 2e-5 * RU(-1, 1);
        double f = S.eval(v, g);
        printf("points %d pairs %zu J %.8e clash %.8e blank %.6e pen %.3e\n", S.n, S.ep.size(), f, S.clash, S.blankA,
               S.pen);
        for (int z = 0; z < 4; z++) {
            vector<double> d(v.size());
            for (size_t i = 0; i < v.size(); i++)
                d[i] = (z == 0 || (z == 1 && (int)i < 2 * S.nv) || (z == 2 && (int)i >= 2 * S.nv && (int)i < S.iG) ||
                        (z == 3 && (int)i >= S.iG))
                           ? RU(-1, 1)
                           : 0;
            double e = 1e-7, gd = 0;
            for (size_t i = 0; i < v.size(); i++)
                gd += g[i] * d[i], w[i] = v[i] + e * d[i];
            double a = S.eval(w, h);
            for (size_t i = 0; i < v.size(); i++)
                w[i] = v[i] - e * d[i];
            double b = S.eval(w, h);
            printf("  gradient %d: %.8e  numeric %.8e\n", z, gd, (a - b) / 2 / e);
        }
        return 0;
    }
    if (en("AUTO", 0) > 0) {
        Soft S;
        vector<double> v;
        S.build(F, v);
        vector<double> g(v.size());
        printf("start J %.8e clash %.8e blank %.6e\n", S.eval(v, g), S.clash, S.blankA);
    }
    double last = 9;
    for (int b = 0; el() < secs; b++) {
        if (CYC)
            RHO = b % 3 == 0 ? .04 : b % 3 == 1 ? .01 : .003;
        adapt(F, dl, GMIN, GROW);
        Soft S;
        vector<double> v;
        S.build(F, v);
        int used;
        double f = soften(S, v, CYC ? 150 : 1000, min(MARG * .4, RHO * .6), FT, used);
        S.back(F, v);
        double cr = crossing(F);
        saveMap(av[2], F, S.blankA);
        printf("block %d points %d pairs %zu its %d J %.6e (1/J %.0f) clash %.6e blank %.6e pen %.1e ten %.1e cross "
               "%.1e cell %.6f %.6f %.6f %.6f  %.0fs\n",
               b, S.n, S.ep.size(), used, f, 1 / f, S.clash, S.blankA, S.pen, S.ten, cr, F.G[0], F.G[1], F.G[2], F.G[3],
               el());
        fflush(stdout);
        if (b % 3 == 2 || !CYC) {
            if (fabs(last - f) < 10 * FT * f)
                break;
            last = f;
        }
    }
}
