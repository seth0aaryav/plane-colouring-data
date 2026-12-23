// soft.cpp : chance that a random unit segment is one-coloured, for the six-colour row pattern (one prototype tile
// between B(x) and F(x), 0<=x<=w; rows H apart; offset d0), with derivatives. self : both ends in the same tile; next :
// ends in tiles of the same colour in neighbouring rows of the same triple (mirrored copy); row : ends in tiles of the
// same colour in one row (only if 2w < 1)
#include <algorithm>
#include <cmath>
#include <cstring>
#include <thread>
#include <vector>
using namespace std;
static inline double pos(double v0, double v1, double dx, double &g0,
                         double &g1) { // integral of the positive part of a linear function, with derivatives
    if (v0 <= 0 && v1 <= 0) {
        g0 = g1 = 0;
        return 0;
    }
    if (v0 >= 0 && v1 >= 0) {
        g0 = g1 = dx / 2;
        return dx * (v0 + v1) / 2;
    }
    double d = v0 - v1;
    if (v0 > 0) {
        double t = v0 / d;
        g0 = dx * t * (2 - t) / 2;
        g1 = dx * t * t / 2;
        return dx * v0 * t / 2;
    }
    double t = -v1 / d;
    g1 = dx * t * (2 - t) / 2;
    g0 = dx * t * t / 2;
    return dx * v1 * t / 2;
}
struct Acc {
    vector<double> gB, gF;
    double gH = 0, self = 0, next = 0;
};
static void work(int nb, const double *xb, const double *B, int nf, const double *xf, const double *F, double w,
                 double H, double d0, int N, int i0, int i1, double t0, double t1, Acc &A) {
    A.gB.assign(nb, 0);
    A.gF.assign(nf, 0);
    const double h = w / 2, dt = (t1 - t0) / N;
    vector<double> v(nb), fr(nb);
    vector<int> id(nb);
    auto loc = [&](double x, int g) {
        while (g + 2 < nf && xf[g + 1] < x)
            g++;
        while (g > 0 && xf[g] > x)
            g--;
        return g;
    };
    for (int q = i0; q < i1; q++) {
        double th = t0 + (q + .5) * dt, c = cos(th), s = sin(th);
        for (int term = 0; term < 3; term++) {
            double sum = 0;
            int g = 0;
            bool have = false;
            double sg = term ? -1 : 1, off = term == 0 ? c
                                                       : (term == 1 ? 3 * h + w + d0 : 3 * h + w + d0 - 3 * w) -
                                                             c; // partner coordinate on the wave: off + sg * x
            double lo = term ? off - w : -off, hi = term ? off : w - off;
            lo = max(lo, 0.);
            hi = min(hi, w);
            if (hi - lo < 1e-12)
                continue;
            int a = upper_bound(xb, xb + nb, lo) - xb - 1, b = lower_bound(xb, xb + nb, hi) - xb;
            a = max(a, 0);
            b = min(b, nb - 1);
            double cst = term ? s - H : -s;
            double pv = 0, px = 0;
            int pg = 0;
            double pf = 0;
            int pi = 0;
            double pr = 0;
            for (int i = a; i <= b; i++) {
                double x = min(max(xb[i], lo), hi);
                int j = i;
                double r = 0;
                double bv = B[i];
                if (x != xb[i]) {
                    j = x > xb[i] ? i : i - 1;
                    r = (x - xb[j]) / (xb[j + 1] - xb[j]);
                    bv = B[j] + r * (B[j + 1] - B[j]);
                }
                double y = min(max(off + sg * x, 0.), w);
                if (i == a)
                    g = upper_bound(xf, xf + nf, y) - xf - 1, g = min(max(g, 0), nf - 2);
                g = loc(y, g);
                double f = (y - xf[g]) / (xf[g + 1] - xf[g]), val = F[g] + f * (F[g + 1] - F[g]) + cst - bv;
                if (have && x > px) {
                    double g0, g1, z = pos(pv, val, x - px, g0, g1);
                    if (z > 0) {
                        sum += z;
                        g0 *= dt;
                        g1 *= dt;
                        A.gF[pg] += g0 * (1 - pf);
                        A.gF[pg + 1] += g0 * pf;
                        A.gF[g] += g1 * (1 - f);
                        A.gF[g + 1] += g1 * f;
                        A.gB[pi] -= g0 * (1 - pr);
                        if (pr > 0)
                            A.gB[pi + 1] -= g0 * pr;
                        A.gB[j] -= g1 * (1 - r);
                        if (r > 0)
                            A.gB[j + 1] -= g1 * r;
                        if (term)
                            A.gH -= g0 + g1;
                    }
                }
                have = true;
                pv = val;
                px = x;
                pg = g;
                pf = f;
                pi = j;
                pr = r;
            }
            (term ? A.next : A.self) += sum * dt;
        }
    }
}
extern "C" double conf(int nb, const double *xb, const double *B, int nf, const double *xf, const double *F, double w,
                       double H, double d0, int N, int threads, double *gB, double *gF, double *gH, double *parts) {
    const double t0 = 1.0, t1 = M_PI - 1.0;
    vector<Acc> A(threads);
    vector<thread> T;
    for (int k = 0; k < threads; k++)
        T.emplace_back([&, k] {
            work(nb, xb, B, nf, xf, F, w, H, d0, N, (long)N * k / threads, (long)N * (k + 1) / threads, t0, t1, A[k]);
        });
    for (auto &t : T)
        t.join();
    double self = 0, next = 0;
    *gH = 0;
    for (int i = 0; i < nb; i++)
        gB[i] = 0;
    for (int i = 0; i < nf; i++)
        gF[i] = 0;
    for (auto &a : A) {
        self += a.self;
        next += a.next;
        *gH += a.gH;
        for (int i = 0; i < nb; i++)
            gB[i] += a.gB[i];
        for (int i = 0; i < nf; i++)
            gF[i] += a.gF[i];
    }
    double row = 0, e = 1 - 2 * w;
    if (e > 0) {
        double m = acos(2 * w), L = min(F[0], F[nf - 1]) - max(B[0], B[nb - 1]);
        int M = 400;
        for (int i = 0; i < M; i++) {
            double th = m * (i + .5) / M;
            row += 2 * (m / M) * (cos(th) - 2 * w) * (L - sin(th));
        }
    }
    double k = (2 / (w * H)) * (1 / (2 * M_PI)) * 2, tot = k * (self + next + row);
    for (int i = 0; i < nb; i++)
        gB[i] *= k;
    for (int i = 0; i < nf; i++)
        gF[i] *= k;
    *gH = *gH * k - tot / H;
    parts[0] = k * self;
    parts[1] = k * next;
    parts[2] = k * row;
    return tot;
}
