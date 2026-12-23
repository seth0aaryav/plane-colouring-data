// lenstest obj map d0 : opens a lens in every border between two ordinary tiles (one at a time, then all good ones) and
// reports the limit of d
#include "six.hpp"
int main(int ac, char **av) {
    int o = atoi(av[1]);
    Foam F;
    if (!loadMap(av[2], F))
        return 1;
    double d0 = atof(av[3]);
    rg.seed(1);
    auto lim = [&](Foam &G) {
        G.d6 = d0;
        OBJ = 0;
        TEN = 1e-9;
        double E = solveE(G, .08);
        OBJ = o;
        double r = solveD(G, .08, 1e-3, 15, 400);
        r = solveD(G, .04, 1e-4, 15, 400);
        OBJ = 0;
        double c = crossing(G);
        if (c > 1e-4)
            r = o == 1 ? 0 : 9;
        (void)E;
        return r;
    };
    Foam B = F;
    double r0 = lim(B);
    printf("before: %.7f\n", r0);
    int ne = F.ne();
    vector<pair<double, int>> R;
    for (int e = 0; e < ne; e++)
        if (!F.dead[e] && F.cl[2 * e] >= 0 && F.cl[2 * e + 1] >= 0) {
            for (double at : {.5, .25, .75}) {
                Foam G = F;
                if (!lens(G, e, G.len(e) * at, .05) || !G.check()) {
                    printf("border %d (colours %d %d, length %.3f): no lens at %.2f\n", e, F.cl[2 * e], F.cl[2 * e + 1],
                           F.len(e), at);
                    continue;
                }
                double r = lim(G);
                printf("border %d (colours %d %d, length %.3f) lens at %.2f: limit %.7f\n", e, F.cl[2 * e],
                       F.cl[2 * e + 1], F.len(e), at, r);
                fflush(stdout);
                if (at == .5)
                    R.push_back({r, e});
            }
        }
    // all borders longer than .5
    Foam G = F;
    int n = 0;
    for (int e = 0; e < ne; e++)
        if (!F.dead[e] && F.cl[2 * e] >= 0 && F.cl[2 * e + 1] >= 0 && F.len(e) > .74)
            n += lens(G, e, G.len(e) * .5, .05);
    double r = lim(G);
    printf("lenses in all %d long borders: limit %.7f, valid %d\n", n, r, G.check());
    saveMap("lens_all.gmap", G, r);
}
