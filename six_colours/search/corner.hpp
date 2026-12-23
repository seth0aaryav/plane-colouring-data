// corner.hpp : exact junction step. At an optimum the three colours meeting at a junction have equal cost there (cost
// of colour c at p = length of the unit circle around p inside c; a gap costs pi/LAM), and every border is a level line
// "cost left = cost right". The junction is put on the triple point and the three borders are traced from it.
#pragma once
#include "soft_run.hpp"
struct Arcs {
    struct Sg {
        double x0, y0, x1, y1;
    };
    vector<Sg> sg;
    vector<int> st, tc;
    double X, Y; // sides of tile copies that can meet unit circles around points near (X,Y)
    void build(const Foam &F, const vector<vector<pt>> &R, const vector<int> &c, double x, double y, double rad) {
        X = x;
        Y = y;
        sg.clear();
        st.clear();
        tc.clear();
        double D = F.det(), nu = hypot(F.G[0], F.G[1]), nw = hypot(F.G[2], F.G[3]);
        for (size_t f = 0; f < R.size(); f++)
            if (c[f] >= 0) {
                double mx = 0, my = 0, r = 0;
                for (auto &p : R[f])
                    mx += p.first, my += p.second;
                mx /= R[f].size();
                my /= R[f].size();
                for (auto &p : R[f])
                    r = max(r, hypot(p.first - mx, p.second - my));
                double q = 1 + rad + r, ex = x - mx, ey = y - my, a0 = (ex * F.G[3] - ey * F.G[2]) / D,
                       b0 = (F.G[0] * ey - F.G[1] * ex) / D;
                int ra = (int)ceil(q * nw / D) + 1, rb = (int)ceil(q * nu / D) + 1;
                for (int b = (int)floor(b0) - rb; b <= b0 + rb; b++)
                    for (int a = (int)floor(a0) - ra; a <= a0 + ra; a++) {
                        double ox = a * F.G[0] + b * F.G[2], oy = a * F.G[1] + b * F.G[3];
                        if (hypot(ex - ox, ey - oy) > q)
                            continue;
                        size_t s0 = sg.size();
                        int n = R[f].size();
                        for (int i = 0; i < n; i++) {
                            auto &p = R[f][i], &z = R[f][(i + 1) % n];
                            double ax = p.first + ox - x, ay = p.second + oy - y, bx = z.first + ox - x,
                                   by = z.second + oy - y, da = hypot(ax, ay), db = hypot(bx, by),
                                   l = hypot(bx - ax, by - ay);
                            if (l < 1e-13 || max(da, db) < 1 - rad || min(da, db) - l > 1 + rad)
                                continue;
                            sg.push_back({ax + x, ay + y, bx + x, by + y});
                        }
                        if (sg.size() > s0)
                            st.push_back(s0), tc.push_back(F.cs(c[f], b));
                    }
            }
        st.push_back(sg.size());
    }
    void at(double x, double y, double *L) const { // L[0..5] arcs, L[6] = cost of a gap
        for (int i = 0; i < 6; i++)
            L[i] = 0;
        L[6] = LAM > 0 ? M_PI / LAM : 1e9;
        for (size_t t = 0; t + 1 < st.size(); t++) {
            double s = 0;
            int cr = 0;
            for (int i = st[t]; i < st[t + 1]; i++) {
                const Sg &q = sg[i];
                double ax = q.x0 - x, ay = q.y0 - y, ex = q.x1 - q.x0, ey = q.y1 - q.y0, al = ex * ex + ey * ey,
                       be = ax * ex + ay * ey, ga = ax * ax + ay * ay - 1, gb = ga + 2 * be + al;
                if (ga < 0 && gb < 0)
                    continue;
                double di = be * be - al * ga;
                if (di <= 0)
                    continue;
                double sq = sqrt(di);
                for (int z = 0; z < 2; z++) {
                    double k = (-be + (z ? sq : -sq)) / al;
                    if (z ? !(gb >= 0 && ga < 0) && !(k >= 0 && k < 1) : !(ga >= 0 && gb < 0) && !(k >= 0 && k < 1))
                        continue;
                    if (z && ga < 0 && gb < 0)
                        continue;
                    double px = ax + k * ex, py = ay + k * ey, th = atan2(py, px);
                    s += (ex * px + ey * py > 0 ? -th : th);
                    cr++;
                }
            }
            if (!cr)
                continue;
            s = fmod(s, 2 * M_PI);
            if (s < 0)
                s += 2 * M_PI;
            if (s > 2 * M_PI - 1e-3)
                s = 0;
            L[tc[t]] += s;
        }
    }
};
static inline int ci(int c) { return c < 0 ? 6 : c; }
// one junction: returns false when nothing sensible was found (map unchanged then)
static bool junction(Foam &F, int v, double maxmove, double reach, double *info = nullptr) {
    vector<int> H;
    for (int h = 0; h < F.nh(); h++)
        if (F.ok(h) && F.org[h] == v) {
            H.push_back(h);
            break;
        }
    if (H.empty())
        return false;
    for (int i = 0; i < 6; i++) {
        int g = F.prv(H.back()) ^ 1;
        if (g == H[0])
            break;
        H.push_back(g);
    }
    if (H.size() != 3)
        return false;
    int c[3];
    for (int i = 0; i < 3; i++)
        c[i] = ci(F.cl[H[i]]);
    if (c[0] == c[1] || c[1] == c[2] || c[0] == c[2])
        return false;
    vector<int> col;
    auto R = F.faces(&col);
    double x0 = F.x[v], y0 = F.y[v];
    Arcs A;
    A.build(F, R, col, x0, y0, maxmove + reach + .01);
    double L[7];
    auto D = [&](double x, double y, double *d) {
        A.at(x, y, L);
        d[0] = L[c[0]] - L[c[1]];
        d[1] = L[c[1]] - L[c[2]];
        d[2] = L[c[0]];
    };
    double d[3], d0[3], x = x0, y = y0;
    D(x, y, d);
    memcpy(d0, d, sizeof d);
    if (L[c[0]] < 1e-9 && L[c[1]] < 1e-9 && L[c[2]] < 1e-9)
        return false;
    const double e = 2e-5;
    bool ok = false;
    double bestm = 1e9, bx = x, by = y;
    // walk on each border's level line towards the junction (and past it) until the third colour costs the same
    for (int i = 0; i < 3; i++) {
        int l = c[i], r = c[(i + 2) % 3], o = c[(i + 1) % 3];
        auto f = [&](double u, double w) {
            A.at(u, w, L);
            return L[l] - L[r];
        };
        auto O = F.line(H[i]);
        auto grad = [&](double u, double w, double &gx, double &gy) {
            gx = (f(u + e, w) - f(u - e, w)) / 2 / e;
            gy = (f(u, w + e) - f(u, w - e)) / 2 / e;
        };
        auto fix = [&](double &u, double &w) {
            double u0 = u, w0 = w;
            for (int k = 0; k < 12; k++) {
                double v0 = f(u, w);
                if (fabs(v0) < 1e-9)
                    return true;
                double gx, gy;
                grad(u, w, gx, gy);
                double g2 = gx * gx + gy * gy;
                if (g2 < 1e-8)
                    return false;
                double st = min(1., .002 / (fabs(v0) / sqrt(g2) + 1e-15));
                u -= st * v0 * gx / g2;
                w -= st * v0 * gy / g2;
                if (hypot(u - u0, w - w0) > .006)
                    return false;
            }
            return fabs(f(u, w)) < 1e-6;
        };
        for (double from : {.004, .01, .02, .03}) {
            double acc = 0;
            size_t k = 1;
            while (k < O.size() && acc < from)
                acc += hypot(O[k].first - O[k - 1].first, O[k].second - O[k - 1].second), k++;
            k--;
            double u = O[k].first, w = O[k].second;
            if (hypot(u - x0, w - y0) > maxmove + reach || !fix(u, w))
                continue;
            A.at(u, w, L);
            double t0 = L[o] - .5 * (L[l] + L[r]);
            if (t0 <= 0 || L[l] < 1e-7)
                continue;
            size_t k2 = k ? k - 1 : 0;
            double dx = O[k2].first - u, dy = O[k2].second - w, tot = 0, ds = 2e-4;
            bool hit = false;
            if (hypot(dx, dy) < 1e-7)
                dx = x0 - u, dy = y0 - w;
            while (tot < .05) {
                double gx, gy;
                grad(u, w, gx, gy);
                double g = hypot(gx, gy);
                if (g < 1e-4)
                    break;
                double tx = gy / g, ty = -gx / g;
                if (tx * dx + ty * dy < 0)
                    tx = -tx, ty = -ty;
                double u1 = u + ds * tx, w1 = w + ds * ty;
                if (!fix(u1, w1) || hypot(u1 - u, w1 - w) < .1 * ds || hypot(u1 - x0, w1 - y0) > maxmove + .02)
                    break;
                A.at(u1, w1, L);
                double t1 = L[o] - .5 * (L[l] + L[r]);
                if (t1 <= 0) {
                    double lo = 0, hi = 1;
                    for (int q = 0; q < 30; q++) {
                        double m = (lo + hi) / 2, um = u + m * (u1 - u), wm = w + m * (w1 - w);
                        fix(um, wm);
                        A.at(um, wm, L);
                        if (L[o] - .5 * (L[l] + L[r]) > 0)
                            lo = m;
                        else
                            hi = m;
                    }
                    u += hi * (u1 - u);
                    w += hi * (w1 - w);
                    fix(u, w);
                    hit = true;
                    break;
                }
                dx = tx;
                dy = ty;
                u = u1;
                w = w1;
                tot += ds;
            }
            if (!hit || hypot(u - x0, w - y0) > maxmove)
                continue;
            D(u, w, d);
            if (hypot(d[0], d[1]) > 1e-4)
                continue;
            double m = hypot(u - x0, w - y0);
            if (m < bestm)
                bestm = m, bx = u, by = w, ok = true;
            break;
        }
    }
    if (ok) {
        x = bx;
        y = by;
        D(x, y, d);
    }
    if (info) {
        info[0] = hypot(x - x0, y - y0);
        info[1] = hypot(d0[0], d0[1]);
        info[2] = hypot(d[0], d[1]);
        info[3] = d[2];
    }
    if (!ok)
        return false;
    // trace the borders
    vector<vector<pt>> T(3);
    for (int i = 0; i < 3; i++) {
        int l = c[i], r = c[(i + 2) % 3], o = c[(i + 1) % 3];
        auto f = [&](double u, double w) {
            A.at(u, w, L);
            return L[l] - L[r];
        };
        auto third = [&](double u, double w) {
            A.at(u, w, L);
            return L[o] - .5 * (L[l] + L[r]);
        };
        double px = x, py = y, dx = 0, dy = 0, ds = 3e-4, tot = 0;
        while (tot < reach) {
            double gx = (f(px + e, py) - f(px - e, py)) / 2 / e, gy = (f(px, py + e) - f(px, py - e)) / 2 / e,
                   g = hypot(gx, gy);
            if (g < 1e-4)
                break;
            double tx = gy / g, ty = -gx / g;
            if (tot == 0) {
                if (third(px + 5 * e * tx, py + 5 * e * ty) < third(px - 5 * e * tx, py - 5 * e * ty))
                    tx = -tx, ty = -ty;
            } else if (tx * dx + ty * dy < 0)
                tx = -tx, ty = -ty;
            double qx = px + ds * tx, qy = py + ds * ty;
            bool good = true;
            for (int k = 0; k < 6; k++) {
                double v0 = f(qx, qy);
                if (fabs(v0) < 1e-9)
                    break;
                double ux = (f(qx + e, qy) - f(qx - e, qy)) / 2 / e, uy = (f(qx, qy + e) - f(qx, qy - e)) / 2 / e,
                       u2 = ux * ux + uy * uy;
                if (u2 < 1e-8) {
                    good = false;
                    break;
                }
                qx -= v0 * ux / u2;
                qy -= v0 * uy / u2;
            }
            A.at(qx, qy, L);
            if (!good || hypot(qx - px, qy - py) > 3 * ds || hypot(qx - px, qy - py) < .2 * ds ||
                (L[l] < 1e-7 && L[r] < 1e-7))
                break;
            dx = tx;
            dy = ty;
            px = qx;
            py = qy;
            T[i].push_back({px, py});
            tot += ds;
            ds = min(.004, ds * 1.35);
        }
    }
    // splice: old border from the point nearest to the end of the traced piece
    vector<vector<pt>> N(3);
    for (int i = 0; i < 3; i++) {
        auto O = F.line(H[i]);
        if (F.org[H[i] ^ 1] == v)
            return false;
        double ex = T[i].empty() ? x : T[i].back().first, ey = T[i].empty() ? y : T[i].back().second, best = 1e9;
        size_t at = 0;
        for (size_t k = 1; k < O.size(); k++) {
            double d1 = hypot(O[k].first - ex, O[k].second - ey);
            if (d1 < best)
                best = d1, at = k;
        }
        if (best > .02 && !T[i].empty())
            return false; // skip old points that lie behind the end
        vector<pt> Q = T[i];
        size_t k = at;
        if (k + 1 < O.size()) {
            double ux = O[k + 1].first - O[k].first, uy = O[k + 1].second - O[k].second;
            if ((O[k].first - ex) * ux + (O[k].second - ey) * uy < .3 * hypot(ux, uy) * 1e-3)
                k++;
        }
        for (; k + 1 < O.size(); k++)
            Q.push_back(O[k]);
        if (Q.empty())
            Q.push_back({(x + O.back().first) / 2, (y + O.back().second) / 2});
        N[i] = Q;
    }
    F.x[v] = x;
    F.y[v] = y;
    for (int i = 0; i < 3; i++)
        F.setInner(H[i], N[i]);
    return true;
}
static double valueOf(const Foam &F, double *clash = nullptr, double *bl = nullptr) {
    double t = TENS;
    TENS = 0;
    Soft S;
    vector<double> v;
    S.build(F, v);
    vector<double> g(v.size());
    double f = S.eval(v, g);
    TENS = t;
    if (clash)
        *clash = S.clash;
    if (bl)
        *bl = S.blankA;
    return f;
}
