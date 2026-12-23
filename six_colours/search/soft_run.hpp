#pragma once
#include "soft.hpp"
// quick local optimum with re-spaced points; returns the best clean value (J) and leaves the map there
struct Res {
    double J, clash, blank, cross;
};
static Res quick(Foam &F, double secs, double dl, double gm, int maxb = 60, double cutJ = 1e9) {
    auto t0 = chrono::steady_clock::now();
    auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    Res best{9, 9, 9, 9};
    Foam B = F;
    double last = 9;
    int stall = 0;
    for (int b = 0; b < maxb && el() < secs; b++) {
        double g0 = GMIN;
        GMIN = gm;
        resample(F, dl);
        GMIN = g0;
        Soft S;
        vector<double> v;
        S.build(F, v);
        int used;
        double f = soften(S, v, 300, MARG * .4, 1e-6, used);
        S.back(F, v);
        if (!(f == f) || S.dt < 1 || f < 0 || f > 1)
            break;
        double cr = crossing(F);
        Res r{f, S.clash, S.blankA, cr};
        bool ok = S.pen < .02 * f && cr < 1e-6 && S.clash > 0;
        if (ok && f < best.J)
            best = r, B = F;
        if (b > 6 && best.J > cutJ)
            break;
        if (fabs(last - f) < 3e-4 * f) {
            if (++stall > 2)
                break;
        } else
            stall = 0;
        last = f;
    }
    F = B;
    return best;
}
