// sixhunt mode seed secs outprefix d0 [maps...] : mode 1 looks for tilings with d6 > d0, mode 2 for d6 < d0. Without
// maps: random patterns by annealing. env NMIN NMAX (tiles per cell), S (colour shift), TQ, STALE, STEP, SWEEPS, RND
// (share of random starts when maps are given)
#include "six.hpp"
int main(int ac, char **av) {
    int mode = atoi(av[1]);
    unsigned sd = atoi(av[2]);
    double secs = atof(av[3]);
    string out = av[4];
    double d0 = atof(av[5]);
    vector<string> maps(av + 6, av + ac);
    rg.seed(sd * 7919ull + 29);
    auto env = [](const char *n, double d) { return getenv(n) ? atof(getenv(n)) : d; };
    double nmin = env("NMIN", 7), nmax = env("NMAX", 14), H = env("H", .06), tq = env("TQ", .3),
           step = env("STEP", .002);
    int S = env("S", 0), stale_max = env("STALE", 600), sweeps = env("SWEEPS", 1200);
    double rnd = env("RND", 0), ecut = env("ECUT", 1e9);
    TEN = env("TEN", 1e-8);
    SD = env("SD", .08);
    auto t0 = chrono::steady_clock::now();
    auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    int chain = 0;
    double glob = mode == 1 ? 0 : 9;
    long hops = 0;
    auto better = [&](double a, double b) { return mode == 1 ? a > b : a < b; };
    while (el() < secs) {
        Foam F;
        string src;
        double e = 0;
        if (maps.size() && U01() >= rnd) {
            src = maps[(chain + sd) % maps.size()];
            if (!loadMap(src, F)) {
                printf("cannot use %s\n", src.c_str());
                chain++;
                continue;
            }
        } else {
            Pix P;
            P.k = 5;
            P.s = S;
            double N = floor(RU(nmin, nmax + 1)), A = N * RU(.36, .44), q = sqrt(A) * exp(RU(-.7, .7)),
                   a = RU(M_PI / 3, 2 * M_PI / 3), w = A / (q * sin(a));
            if (S)
                A = N * .4;
            P.G[0] = q;
            P.G[1] = 0;
            P.G[2] = w * cos(a);
            P.G[3] = w * sin(a);
            P.n1 = max(6, (int)lround(q / H));
            P.n2 = max(6, (int)lround(w / H));
            e = P.annealSix(sweeps, RU(.0003, .003), d0, 1, .05, .002, 15);
            if (!P.clean(.05 / (fabs(P.G[0] * P.G[3] - P.G[1] * P.G[2]) / (P.n1 * P.n2))))
                continue;
            if (!P.toFoam(F))
                continue;
            char b[80];
            snprintf(b, 80, "random N %.0f e %.5f", N, e);
            src = b;
            if (e > ecut)
                continue;
        }
        chain++;
        F.d6 = d0;
        double E = solveE(F, SD), E0 = E, cb = glob;
        if (E > .5)
            continue;
        E = relaxE(F, E, 12);
        auto te = TE, tb = TE;
        auto tr = TR, trb = TR;
        Foam B = F;
        double Eb = E;
        int stale = 0;
        long h0 = hops;
        double best = 0;
        cb = mode == 1 ? 0 : 9;
        (void)best;
        while (el() < secs && stale < stale_max) {
            hops++;
            stale++;
            Foam G = F;
            double s;
            if (hops == h0 + 1)
                s = E;
            else {
                if (!kick(G, te, tr))
                    continue;
                s = solveE(G, SD, E * 1.5);
                if (s > 6 * E + 1e-9)
                    continue;
                s = relaxE(G, s, 4);
            }
            if (crossing(G) > 1e-3)
                continue;
            if (s < 1e-11) {
                Foam Q = G;
                OBJ = mode;
                double t = TEN;
                TEN = 1e-10;
                double r = solveD(Q, SD, 1e-3);
                r = solveD(Q, SD / 2, 1e-4);
                OBJ = 0;
                TEN = t;
                bool ok = crossing(Q) < 1e-4 && Q.check();
                if (ok && better(r, cb)) {
                    cb = r;
                    vector<int> c;
                    Q.faces(&c);
                    int g = 0;
                    for (int z : c)
                        g += z < 0;
                    if (better(r, glob))
                        glob = r, saveMap(out + "_s" + to_string(sd) + "_best.gmap", Q, r);
                    saveMap(out + "_s" + to_string(sd) + "_c" + to_string(chain) + ".gmap", Q, r);
                    printf("HIT %.0fs seed %u chain %d hop %ld at d %.5f limit %.7f tiles %zu sixth %d shift %d cell "
                           "%.4f\n",
                           el(), sd, chain, hops - h0, F.d6, r, c.size(), g, Q.s, Q.det());
                    fflush(stdout);
                }
                double nd = (ok ? (mode == 1 ? max(F.d6, r) : min(F.d6, r)) : F.d6) + (mode == 1 ? step : -step);
                G.d6 = nd;
                s = solveE(G, SD);
                s = relaxE(G, s, 12);
                F = G;
                E = s;
                te = tb = TE;
                tr = trb = TR;
                B = G;
                Eb = s;
                stale = 0;
                continue;
            }
            if (log(s) < log(E) + tq * -log(U01() + 1e-300)) {
                F = G;
                E = s;
                te = TE;
                tr = TR;
            }
            if (s < Eb * .99) {
                Eb = s;
                B = G;
                tb = TE;
                trb = TR;
                stale = 0;
            }
            if (stale % 200 == 199) {
                F = B;
                E = Eb;
                te = tb;
                tr = trb;
            }
        }
        vector<int> c;
        B.faces(&c);
        int g = 0;
        for (int z : c)
            g += z < 0;
        printf("CHAIN %.7f seed %u chain %d %s d %.5f first %.2e best %.2e hops %ld tiles %zu/%d %.0fs\n", cb, sd,
               chain, src.c_str(), B.d6, E0, Eb, hops - h0, c.size(), g, el());
        fflush(stdout);
        saveMap(out + "_s" + to_string(sd) + "_E.gmap", B, Eb);
    }
}
