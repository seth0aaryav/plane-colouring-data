// soft.hpp : free-form periodic colourings; objective J = blank share + LAM * clash rate  (LAM <= 0: clash rate alone).
// clash rate = chance that a random unit segment has two ends of one colour = sum over pairs of equal-coloured tiles of
// a double border integral (see bnd.cpp). variables: corners move freely, inner points of a border move along a fixed
// normal, the period vectors are free.
#pragma once
#include "gap.hpp"
#include <thread>
#include <functional>
static double LAM = 0, SUB = .0025, MARG = .03, OVER = 0, TENS = 0, RHO = .04;
static int THR = 1;
struct Soft {
    int n = 0, nv = 0, iG = 0;
    vector<double> X0, Y0, NX, NY, TT, FU, FZ, SC, PX, PY, gx, gy;
    vector<int> U, Z, WA, WB;
    vector<char> corner;
    double G0[4], G[4], gG[4]; // point = base + (1-t) dU + t dZ + s n
    vector<int> off, id, sa, sb, col, gaps;
    int nf = 0;
    struct EP {
        int f, i, g, j, a, b;
        bool self;
    };
    vector<EP> ep;
    double blankA = 0, clash = 0, dt = 1;
    vector<int> pv, pe;
    struct CN {
        int q, k0, k1;
        double w;
    };
    vector<CN> cn;
    vector<int> ck;
    struct TS {
        int a, b, wa, wb;
        double f;
    };
    vector<TS> ts;
    double pen = 0, ten = 0;
    void build(const Foam &F, vector<double> &v) {
        X0.clear();
        Y0.clear();
        FU.clear();
        FZ.clear();
        vector<double> LE;
        NX.clear();
        NY.clear();
        TT.clear();
        U.clear();
        Z.clear();
        WA.clear();
        WB.clear();
        corner.clear();
        pv.assign(F.vt.size(), -1);
        pe.assign(F.ne(), -1);
        auto addp = [&](double x, double y, double nx, double ny, double t, int u, int z, int wa, int wb, bool c) {
            X0.push_back(x);
            Y0.push_back(y);
            NX.push_back(nx);
            NY.push_back(ny);
            TT.push_back(t);
            U.push_back(u);
            Z.push_back(z);
            WA.push_back(wa);
            WB.push_back(wb);
            corner.push_back(c);
            return (int)X0.size() - 1;
        };
        for (size_t i = 0; i < F.vt.size(); i++)
            if (!F.vt[i])
                pv[i] = addp(F.x[i], F.y[i], 0, 0, 0, -1, -1, 0, 0, true), FU.push_back(0), FZ.push_back(0),
                LE.push_back(RHO);
        nv = X0.size();
        for (int e = 0; e < F.ne(); e++)
            if (!F.dead[e]) {
                auto L = F.line(2 * e);
                double tot = 0, c = 0;
                for (size_t i = 1; i < L.size(); i++)
                    tot += hypot(L[i].first - L[i - 1].first, L[i].second - L[i - 1].second);
                pe[e] = X0.size();
                for (size_t i = 1; i + 1 < L.size(); i++) {
                    double ax = L[i].first - L[i - 1].first, ay = L[i].second - L[i - 1].second,
                           bx = L[i + 1].first - L[i].first, by = L[i + 1].second - L[i].second,
                           la = hypot(ax, ay) + 1e-15, lb = hypot(bx, by) + 1e-15;
                    c += la;
                    double nx = -(ay / la + by / lb), ny = ax / la + bx / lb, q = hypot(nx, ny) + 1e-15;
                    addp(L[i].first, L[i].second, nx / q, ny / q, c / tot, pv[F.org[2 * e]], pv[F.org[2 * e + 1]],
                         F.wa[2 * e], F.wb[2 * e], false);
                    FU.push_back(max(0., 1 - c / min(RHO, tot)));
                    FZ.push_back(max(0., 1 - (tot - c) / min(RHO, tot)));
                    LE.push_back((la + lb) / 2);
                }
            }
        n = X0.size();
        iG = 2 * nv + (n - nv);
        for (int i = 0; i < 4; i++)
            G0[i] = G[i] = F.G[i];
        v.assign(iG + 4, 0.);
        SC.assign(iG + 4, 1.);
        for (int i = 0; i < nv; i++)
            SC[2 * i] = SC[2 * i + 1] = sqrt(.005 / RHO);
        for (int i = nv; i < n; i++)
            SC[nv + i] = sqrt(.005 / max(LE[i], 2e-5));
        for (int i = 0; i < 4; i++)
            SC[iG + i] = .1;
        PX = X0;
        PY = Y0;
        gx.resize(n);
        gy.resize(n);
        off.clear();
        id.clear();
        sa.clear();
        sb.clear();
        col.clear();
        gaps.clear();
        nf = 0;
        vector<char> seen(F.nh(), 0);
        for (int h0 = 0; h0 < F.nh(); h0++)
            if (F.ok(h0) && !seen[h0]) {
                off.push_back(id.size());
                col.push_back(F.cl[h0]);
                if (F.cl[h0] < 0)
                    gaps.push_back(nf);
                nf++;
                int h = h0, a = 0, b = 0;
                do {
                    seen[h] = 1;
                    int e = h / 2, m = F.P[e].size();
                    id.push_back(pv[F.org[h]]);
                    sa.push_back(a);
                    sb.push_back(b);
                    for (int i = 1; i <= m; i++)
                        if (h & 1)
                            id.push_back(pe[e] + m - i), sa.push_back(a + F.wa[h]), sb.push_back(b + F.wb[h]);
                        else
                            id.push_back(pe[e] + i - 1), sa.push_back(a), sb.push_back(b);
                    a += F.wa[h];
                    b += F.wb[h];
                    h = F.nxt[h];
                } while (h != h0);
            }
        off.push_back(id.size());
        pairs(F);
        near();
        ts.clear();
        for (int e = 0; e < F.ne(); e++)
            if (!F.dead[e]) {
                int m = F.P[e].size(), u = pv[F.org[2 * e]], z = pv[F.org[2 * e + 1]];
                for (int i = 0; i <= m; i++) {
                    int a = i ? pe[e] + i - 1 : u, b = i < m ? pe[e] + i : z;
                    double l = hypot(X0[b] + (i == m ? F.sx(F.wa[2 * e], F.wb[2 * e]) : 0) - X0[a],
                                     Y0[b] + (i == m ? F.sy(F.wa[2 * e], F.wb[2 * e]) : 0) - Y0[a]);
                    ts.push_back({a, b, i < m ? 0 : F.wa[2 * e], i < m ? 0 : F.wb[2 * e], 1 / max(l, 1e-5)});
                }
            }
    }
    // candidates for crossings: polygon point q against sides of other walls of the same face closer than .015
    void near() {
        cn.clear();
        ck.clear();
        for (int f = 0; f < nf; f++) {
            int a = off[f], N = off[f + 1] - a;
            vector<double> X(N), Y(N);
            vector<int> wall(N);
            int w = -1;
            for (int q = 0; q < N; q++) {
                X[q] = fx(a + q);
                Y[q] = fy(a + q);
                if (corner[id[a + q]] || w < 0)
                    w++;
                wall[q] = w;
            }
            int W = w + 1;
            for (int q = 0; q < N; q++) {
                int pw = q ? wall[q - 1] : W - 1;
                bool c = corner[id[a + q]];
                int k0 = ck.size();
                for (int k = 0; k < N; k++) {
                    if (wall[k] == wall[q] || (c && wall[k] == pw))
                        continue;
                    int r = k + 1 == N ? 0 : k + 1;
                    double ex = X[r] - X[k], ey = Y[r] - Y[k], l2 = ex * ex + ey * ey + 1e-30,
                           t = max(0., min(1., ((X[q] - X[k]) * ex + (Y[q] - Y[k]) * ey) / l2));
                    if (hypot(X[k] + t * ex - X[q], Y[k] + t * ey - Y[q]) < .015)
                        ck.push_back(k);
                }
                if ((int)ck.size() > k0) {
                    int p = q ? q - 1 : N - 1, r = q + 1 == N ? 0 : q + 1;
                    cn.push_back({a + q, k0, (int)ck.size(),
                                  .5 * (hypot(X[q] - X[p], Y[q] - Y[p]) + hypot(X[r] - X[q], Y[r] - Y[q]))});
                }
            }
        }
    }
    double fx(int q) const { return PX[id[q]] + sa[q] * G[0] + sb[q] * G[2]; }
    double fy(int q) const { return PY[id[q]] + sa[q] * G[1] + sb[q] * G[3]; }
    void pairs(const Foam &F) {
        ep.clear();
        double D = fabs(G[0] * G[3] - G[1] * G[2]), nu = hypot(G[0], G[1]), nw = hypot(G[2], G[3]);
        vector<double> X(id.size()), Y(id.size()), L(id.size()), cx(nf), cy(nf), rd(nf);
        for (size_t q = 0; q < id.size(); q++)
            X[q] = fx(q), Y[q] = fy(q);
        auto nx = [&](int f, int q) { return q + 1 == off[f + 1] ? off[f] : q + 1; };
        for (int f = 0; f < nf; f++) {
            double x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
            for (int q = off[f]; q < off[f + 1]; q++) {
                x0 = min(x0, X[q]);
                x1 = max(x1, X[q]);
                y0 = min(y0, Y[q]);
                y1 = max(y1, Y[q]);
                int r = nx(f, q);
                L[q] = hypot(X[r] - X[q], Y[r] - Y[q]) / 2;
            }
            cx[f] = (x0 + x1) / 2;
            cy[f] = (y0 + y1) / 2;
            double d = 0;
            for (int q = off[f]; q < off[f + 1]; q++)
                d = max(d, hypot(X[q] - cx[f], Y[q] - cy[f]));
            rd[f] = d;
        }
        auto mid = [&](int f, int q, double &x, double &y) {
            int r = nx(f, q);
            x = (X[q] + X[r]) / 2;
            y = (Y[q] + Y[r]) / 2;
        };
        for (int f = 0; f < nf; f++)
            if (col[f] >= 0) {
                for (int q = off[f]; q < off[f + 1]; q++)
                    for (int r = q + 1; r < off[f + 1]; r++) {
                        double x, y, u, w;
                        mid(f, q, x, y);
                        mid(f, r, u, w);
                        if (hypot(x - u, y - w) + L[q] + L[r] > 1 - MARG)
                            ep.push_back({f, q, f, r, 0, 0, true});
                    }
                for (int g = 0; g <= f; g++)
                    if (col[g] >= 0) {
                        double R = 1 + MARG + rd[f] + rd[g], ex = cx[f] - cx[g], ey = cy[f] - cy[g],
                               a0 = (ex * G[3] - ey * G[2]) / D, b0 = (G[0] * ey - G[1] * ex) / D;
                        int ra = (int)ceil(R * nw / D) + 1, rb = (int)ceil(R * nu / D) + 1;
                        for (int b = (int)floor(b0) - rb; b <= b0 + rb; b++)
                            if (F.cs(col[g], b) == col[f])
                                for (int a = (int)floor(a0) - ra; a <= a0 + ra; a++) {
                                    if (f == g && (b < 0 || (b == 0 && a <= 0)))
                                        continue;
                                    double ox = a * G[0] + b * G[2], oy = a * G[1] + b * G[3];
                                    if (hypot(ex - ox, ey - oy) > R)
                                        continue;
                                    double mind = 9;
                                    for (int q = off[f]; q < off[f + 1]; q++)
                                        for (int r = off[g]; r < off[g + 1]; r++)
                                            mind = min(mind, (X[q] - ox - X[r]) * (X[q] - ox - X[r]) +
                                                                 (Y[q] - oy - Y[r]) * (Y[q] - oy - Y[r]));
                                    if (mind < .25) {
                                        for (int q = off[f]; q < off[f + 1]; q++) {
                                            double x, y;
                                            mid(f, q, x, y);
                                            x -= ox;
                                            y -= oy;
                                            for (int r = off[g]; r < off[g + 1]; r++) {
                                                double u, w;
                                                mid(g, r, u, w);
                                                if (hypot(x - u, y - w) + L[q] + L[r] > 1 - MARG)
                                                    ep.push_back({f, q, g, r, a, b, true});
                                            }
                                        }
                                        continue;
                                    } // near each other: both forms of the kernel are exact for disjoint tiles, take
                                      // the regular one
                                    for (int q = off[f]; q < off[f + 1]; q++) {
                                        double x, y;
                                        mid(f, q, x, y);
                                        x -= ox;
                                        y -= oy;
                                        if (hypot(x - cx[g], y - cy[g]) > 1 + MARG + rd[g] + L[q])
                                            continue;
                                        for (int r = off[g]; r < off[g + 1]; r++) {
                                            double u, w;
                                            mid(g, r, u, w);
                                            if (hypot(x - u, y - w) - L[q] - L[r] < 1 + MARG)
                                                ep.push_back({f, q, g, r, a, b, false});
                                        }
                                    }
                                }
                    }
            }
    }
    void place(const vector<double> &v) {
        for (int i = 0; i < 4; i++)
            G[i] = G0[i] + v[iG + i];
        for (int i = 0; i < nv; i++)
            PX[i] = X0[i] + v[2 * i], PY[i] = Y0[i] + v[2 * i + 1];
        for (int i = nv; i < n; i++) {
            int u = U[i], z = Z[i];
            double t = TT[i], s = v[nv + i], a = FU[i], b = FZ[i];
            PX[i] = X0[i] + a * v[2 * u] + b * v[2 * z] + t * (WA[i] * v[iG] + WB[i] * v[iG + 2]) + s * NX[i];
            PY[i] =
                Y0[i] + a * v[2 * u + 1] + b * v[2 * z + 1] + t * (WA[i] * v[iG + 1] + WB[i] * v[iG + 3]) + s * NY[i];
        }
    }
    static inline double lg(double u) { return u * (.5 - u * (.25 - u * (1. / 6 - u * (.125 - u * .1)))); }
    struct Out {
        vector<double> hx, hy;
        double g[4] = {0, 0, 0, 0}, s = 0;
    };
    void part(const vector<double> &X, const vector<double> &Y, size_t e0, size_t e1, Out &o) const {
        static const double GX[3] = {.1127016653792583, .5, .8872983346207417}, GW[3] = {5. / 18, 8. / 18, 5. / 18};
        o.hx.assign(id.size(), 0.);
        o.hy.assign(id.size(), 0.);
        double *hx = o.hx.data();
        double *hy = o.hy.data();
        for (size_t k = e0; k < e1; k++) {
            const EP &P = ep[k];
            int p0 = P.i, p1 = p0 + 1 == off[P.f + 1] ? off[P.f] : p0 + 1, q0 = P.j,
                q1 = q0 + 1 == off[P.g + 1] ? off[P.g] : q0 + 1;
            double ox = P.a * G[0] + P.b * G[2], oy = P.a * G[1] + P.b * G[3];
            double ax = X[p1] - X[p0], ay = Y[p1] - Y[p0], bx = X[q1] - X[q0], by = Y[q1] - Y[q0],
                   cx = X[q0] + ox - X[p0], cy = Y[q0] + oy - Y[p0], la = sqrt(ax * ax + ay * ay),
                   lb2 = bx * bx + by * by, lb = sqrt(lb2), mx = cx + (bx - ax) / 2, my = cy + (by - ay) / 2,
                   md2 = mx * mx + my * my, hl = (la + lb) / 2;
            if (lb < 1e-12 || la < 1e-12)
                continue;
            if (P.self) {
                if (md2 <= (1 - hl) * (1 - hl))
                    continue;
            } else if (md2 >= (1 + hl) * (1 + hl))
                continue;
            double dot = ax * bx + ay * by, SI = 0, ex0 = 0, ey0 = 0, ex1 = 0, ey1 = 0, fx0 = 0, fy0 = 0, fx1 = 0,
                   fy1 = 0;
            int m = max(1, (int)ceil(la / SUB));
            double w = 1. / m;
            bool any = false;
            for (int c = 0; c < m; c++) {
                double tau = (c + .5) * w, dx = cx - tau * ax, dy = cy - tau * ay, be = dx * bx + dy * by,
                       ga = dx * dx + dy * dy - 1, disc = be * be - lb2 * ga, lo[2], hi[2];
                int ni = 0;
                if (P.self) {
                    if (disc <= 0) {
                        lo[0] = 0;
                        hi[0] = 1;
                        ni = 1;
                    } else {
                        double sq = sqrt(disc), t1 = (-be - sq) / lb2, t2 = (-be + sq) / lb2;
                        if (t1 > 0)
                            lo[ni] = 0, hi[ni++] = min(1., t1);
                        if (t2 < 1)
                            lo[ni] = max(0., t2), hi[ni++] = 1;
                    }
                } else {
                    if (disc <= 0)
                        continue;
                    double sq = sqrt(disc), t1 = max(0., (-be - sq) / lb2), t2 = min(1., (-be + sq) / lb2);
                    if (t2 <= t1)
                        continue;
                    lo[0] = t1;
                    hi[0] = t2;
                    ni = 1;
                }
                for (int z = 0; z < ni; z++) {
                    double L = hi[z] - lo[z];
                    for (int r = 0; r < 3; r++) {
                        double t = lo[z] + L * GX[r], wt = L * GW[r] * w, vx = dx + t * bx, vy = dy + t * by,
                               u = ga + t * (2 * be + lb2 * t), f = lg(u), q = wt / (1 + u);
                        SI += wt * f;
                        vx *= q;
                        vy *= q;
                        ex0 -= (1 - tau) * vx;
                        ey0 -= (1 - tau) * vy;
                        ex1 -= tau * vx;
                        ey1 -= tau * vy;
                        fx0 += (1 - t) * vx;
                        fy0 += (1 - t) * vy;
                        fx1 += t * vx;
                        fy1 += t * vy;
                        any = true;
                    }
                }
            }
            if (!any)
                continue;
            double sg = P.self ? -2 : 2;
            o.s += sg * dot * SI;
            double sd = sg * dot, sI = sg * SI;
            hx[p0] += sd * ex0 - sI * bx;
            hy[p0] += sd * ey0 - sI * by;
            hx[p1] += sd * ex1 + sI * bx;
            hy[p1] += sd * ey1 + sI * by;
            double qx0 = sd * fx0 - sI * ax, qy0 = sd * fy0 - sI * ay, qx1 = sd * fx1 + sI * ax,
                   qy1 = sd * fy1 + sI * ay;
            hx[q0] += qx0;
            hy[q0] += qy0;
            hx[q1] += qx1;
            hy[q1] += qy1;
            double sx = qx0 + qx1, sy = qy0 + qy1;
            o.g[0] += P.a * sx;
            o.g[1] += P.a * sy;
            o.g[2] += P.b * sx;
            o.g[3] += P.b * sy;
        }
    }
    double eval(const vector<double> &v, vector<double> &g) {
        EVALS++;
        place(v);
        dt = G[0] * G[3] - G[1] * G[2];
        vector<double> X(id.size()), Y(id.size()), hx(id.size(), 0.), hy(id.size(), 0.);
        for (size_t q = 0; q < id.size(); q++)
            X[q] = fx(q), Y[q] = fy(q);
        for (double &q : gG)
            q = 0;
        double S = 0;
        int T = max(1, THR);
        vector<Out> o(T);
        if (T == 1)
            part(X, Y, 0, ep.size(), o[0]);
        else {
            vector<thread> th;
            for (int t = 0; t < T; t++)
                th.emplace_back([&, t] { part(X, Y, ep.size() * t / T, ep.size() * (t + 1) / T, o[t]); });
            for (auto &t : th)
                t.join();
        }
        for (auto &q : o) {
            S += q.s;
            for (int i = 0; i < 4; i++)
                gG[i] += q.g[i];
            for (size_t i = 0; i < id.size(); i++)
                hx[i] += q.hx[i], hy[i] += q.hy[i];
        }
        double k = 1 / (2 * M_PI);
        S *= k;
        for (double &q : gG)
            q *= k;
        for (double &q : hx)
            q *= k;
        for (double &q : hy)
            q *= k;
        // S / dt = clash rate
        double lam = LAM > 0 ? LAM : 1;
        for (double &q : gG)
            q *= lam;
        for (double &q : hx)
            q *= lam;
        for (double &q : hy)
            q *= lam;
        double tot = lam * S;
        blankA = 0;
        pen = 0;
        for (int f : gaps) {
            double A = 0;
            int a = off[f], b = off[f + 1];
            for (int q = a; q < b; q++) {
                int r = q + 1 == b ? a : q + 1, p = q == a ? b - 1 : q - 1;
                A += X[q] * Y[r] - X[r] * Y[q];
                hx[q] += .5 * (Y[r] - Y[p]);
                hy[q] += .5 * (X[p] - X[r]);
            }
            blankA += A / 2;
        }
        tot += blankA;
        double J = tot / dt;
        clash = S / dt;
        blankA /= dt;
        for (double &q : gG)
            q /= dt;
        gG[0] -= J / dt * G[3];
        gG[1] += J / dt * G[2];
        gG[2] += J / dt * G[1];
        gG[3] -= J / dt * G[0];
        for (double &q : hx)
            q /= dt;
        for (double &q : hy)
            q /= dt;
        fill(gx.begin(), gx.end(), 0.);
        fill(gy.begin(), gy.end(), 0.);
        for (size_t q = 0; q < id.size(); q++) {
            gx[id[q]] += hx[q];
            gy[id[q]] += hy[q];
            gG[0] += sa[q] * hx[q];
            gG[1] += sa[q] * hy[q];
            gG[2] += sb[q] * hx[q];
            gG[3] += sb[q] * hy[q];
        }
        if (OVER > 0)
            thin(J, X, Y);
        ten = 0;
        if (TENS > 0)
            for (auto &q : ts) {
                double x = PX[q.b] + q.wa * G[0] + q.wb * G[2] - PX[q.a],
                       y = PY[q.b] + q.wa * G[1] + q.wb * G[3] - PY[q.a], c = TENS * q.f;
                ten += c * (x * x + y * y);
                c *= 2;
                gx[q.b] += c * x;
                gy[q.b] += c * y;
                gx[q.a] -= c * x;
                gy[q.a] -= c * y;
                gG[0] += q.wa * c * x;
                gG[1] += q.wa * c * y;
                gG[2] += q.wb * c * x;
                gG[3] += q.wb * c * y;
            }
        J += ten;
        fill(g.begin(), g.end(), 0.);
        for (int i = 0; i < 4; i++)
            g[iG + i] = gG[i];
        for (int i = 0; i < nv; i++)
            g[2 * i] += gx[i], g[2 * i + 1] += gy[i];
        for (int i = nv; i < n; i++) {
            double t = TT[i];
            int u = U[i], z = Z[i];
            g[nv + i] += gx[i] * NX[i] + gy[i] * NY[i];
            g[2 * u] += FU[i] * gx[i];
            g[2 * u + 1] += FU[i] * gy[i];
            g[2 * z] += FZ[i] * gx[i];
            g[2 * z + 1] += FZ[i] * gy[i];
            g[iG] += WA[i] * t * gx[i];
            g[iG + 1] += WA[i] * t * gy[i];
            g[iG + 2] += WB[i] * t * gx[i];
            g[iG + 3] += WB[i] * t * gy[i];
        }
        return J;
    }
    // no polygon point may lie beyond another wall of its own face: depth d costs OVER * length * d^2; signed distance
    // to the wall, continuous also when an inner wall point is the nearest one
    void thin(double &J, const vector<double> &X, const vector<double> &Y) {
        auto add = [&](int q, double x, double y) {
            gx[id[q]] += x;
            gy[id[q]] += y;
            gG[0] += sa[q] * x;
            gG[1] += sa[q] * y;
            gG[2] += sb[q] * x;
            gG[3] += sb[q] * y;
        };
        size_t fi = 0;
        for (auto &c : cn) {
            while (c.q >= off[fi + 1])
                fi++;
            int a = off[fi], N = off[fi + 1] - a, q = c.q;
            double best = .015, bt = 0;
            int bk = -1, br = -1, bv = -1;
            for (int i = c.k0; i < c.k1; i++) {
                int k = a + ck[i], r = ck[i] + 1 == N ? a : k + 1;
                double ex = X[r] - X[k], ey = Y[r] - Y[k], l2 = ex * ex + ey * ey;
                if (l2 < 1e-24)
                    continue;
                double t = ((X[q] - X[k]) * ex + (Y[q] - Y[k]) * ey) / l2;
                int vv = -1;
                if (t <= 0)
                    t = 0, vv = k;
                else if (t >= 1)
                    t = 1, vv = r;
                double d = hypot(X[k] + t * ex - X[q], Y[k] + t * ey - Y[q]);
                if (d < best)
                    best = d, bt = t, bk = k, br = r, bv = vv;
            }
            if (bk < 0)
                continue;
            double wl = OVER * c.w;
            if (bv >= 0) {
                if (corner[id[bv]])
                    continue;
                int p = bv == a ? a + N - 1 : bv - 1, r = bv + 1 == a + N ? a : bv + 1;
                if ((X[bv] - X[p]) * (Y[r] - Y[bv]) - (Y[bv] - Y[p]) * (X[r] - X[bv]) <= 0)
                    continue;
                double dx = X[q] - X[bv], dy = Y[q] - Y[bv];
                J += wl * (dx * dx + dy * dy);
                pen += wl * (dx * dx + dy * dy);
                add(q, 2 * wl * dx, 2 * wl * dy);
                add(bv, -2 * wl * dx, -2 * wl * dy);
                continue;
            }
            double ex = X[br] - X[bk], ey = Y[br] - Y[bk], l = hypot(ex, ey),
                   bd = (ex * (Y[q] - Y[bk]) - ey * (X[q] - X[bk])) / l;
            if (bd >= 0)
                continue;
            double z = 2 * wl * bd;
            J += wl * bd * bd;
            pen += wl * bd * bd;
            double nx = -ey / l * z, ny = ex / l * z;
            add(q, nx, ny);
            add(bk, -(1 - bt) * nx, -(1 - bt) * ny);
            add(br, -bt * nx, -bt * ny);
        }
    }
    void back(Foam &F, const vector<double> &v) {
        place(v);
        for (size_t i = 0; i < F.vt.size(); i++)
            if (!F.vt[i])
                F.x[i] = PX[pv[i]], F.y[i] = PY[pv[i]];
        for (int e = 0; e < F.ne(); e++)
            if (!F.dead[e])
                for (size_t i = 0; i < F.P[e].size(); i++)
                    F.P[e][i] = {PX[pe[e] + i], PY[pe[e] + i]};
        for (int i = 0; i < 4; i++)
            F.G[i] = G[i];
    }
    double shift(const vector<double> &v) {
        place(v);
        double m = 0;
        for (int i = 0; i < n; i++)
            m = max(m, hypot(PX[i] - X0[i], PY[i] - Y0[i]));
        for (int i = 0; i < 4; i++)
            m = max(m, fabs(v[iG + i]));
        return m;
    }
};
// new points without changing the shape: long pieces are cut, points that are too close together are dropped. Wanted
// spacing: gm near the corners, growing by (gr-1) per unit, at most dl
static void adapt(Foam &F, double dl, double gm, double gr) {
    for (int e = 0; e < F.ne(); e++)
        if (!F.dead[e]) {
            auto L = F.line(2 * e);
            vector<double> c(1, 0);
            for (size_t i = 1; i < L.size(); i++)
                c.push_back(c.back() + hypot(L[i].first - L[i - 1].first, L[i].second - L[i - 1].second));
            double tot = c.back();
            auto want = [&](double t) { return min(dl, gm + (gr - 1) * min(t, tot - t)); };
            vector<pt> K(1, L[0]);
            vector<double> kc(1, 0);
            for (size_t i = 1; i + 1 < L.size(); i++) {
                double w = want(c[i]);
                if (c[i] - kc.back() < .35 * w || (tot - c[i]) < .35 * want(tot))
                    continue;
                K.push_back(L[i]);
                kc.push_back(c[i]);
            }
            K.push_back(L.back());
            kc.push_back(tot);
            vector<pt> N;
            for (size_t i = 0; i + 1 < K.size(); i++) {
                if (i)
                    N.push_back(K[i]);
                double l = kc[i + 1] - kc[i], w = min(want(kc[i]), want(kc[i + 1])), w2 = want((kc[i] + kc[i + 1]) / 2);
                int m = max(1, (int)floor(l / max(w, .5 * w2) + .4));
                for (int q = 1; q < m; q++)
                    N.push_back({K[i].first + (K[i + 1].first - K[i].first) * q / m,
                                 K[i].second + (K[i + 1].second - K[i].second) * q / m});
            }
            if (N.empty())
                N.push_back({(L[0].first + L.back().first) / 2, (L[0].second + L.back().second) / 2});
            F.P[e] = N;
        }
}
// L-BFGS in scaled variables; stops when a point has moved further than lim (pairs must be rebuilt)
static double soften(Soft &S, vector<double> &v, int maxit, double lim, double ftol, int &used, bool verb = false) {
    const int M = 40;
    int n = v.size();
    vector<vector<double>> s(M, vector<double>(n)), y(M, vector<double>(n));
    vector<double> rho(M), al(M), g(n), g2(n), d(n), w(n), &C = S.SC;
    double f = S.eval(v, g);
    for (int i = 0; i < n; i++)
        g[i] *= C[i];
    int cnt = 0;
    used = 0;
    int slow = 0; // g: gradient for the scaled variable v/C
    for (int it = 0; it < maxit; it++) {
        used++;
        for (int i = 0; i < n; i++)
            d[i] = -g[i];
        int K = min(cnt, M);
        for (int j = 0; j < K; j++) {
            int c = (cnt - 1 - j) % M;
            double q = 0;
            for (int i = 0; i < n; i++)
                q += s[c][i] * d[i];
            al[c] = q * rho[c];
            for (int i = 0; i < n; i++)
                d[i] -= al[c] * y[c][i];
        }
        if (K) {
            int c = (cnt - 1) % M;
            double yy = 0;
            for (int i = 0; i < n; i++)
                yy += y[c][i] * y[c][i];
            double q = 1 / (rho[c] * yy);
            for (double &z : d)
                z *= q;
        }
        for (int j = K - 1; j >= 0; j--) {
            int c = (cnt - 1 - j) % M;
            double q = 0;
            for (int i = 0; i < n; i++)
                q += y[c][i] * d[i];
            q = al[c] - q * rho[c];
            for (int i = 0; i < n; i++)
                d[i] += q * s[c][i];
        }
        double gd = 0, mx = 0;
        for (int i = 0; i < n; i++)
            gd += g[i] * d[i], mx = max(mx, fabs(d[i] * C[i]));
        if (gd >= 0) {
            if (!cnt)
                break;
            cnt = 0;
            continue;
        }
        double cap = K ? 2e-3 : 1e-5, t = mx > cap ? cap / mx : (K ? 1 : cap / (mx + 1e-300)), f2 = 0;
        bool ok = false;
        for (int ls = 0; ls < 30; ls++) {
            for (int i = 0; i < n; i++)
                w[i] = v[i] + t * d[i] * C[i];
            f2 = S.eval(w, g2);
            if (f2 <= f + 1e-4 * t * gd) {
                ok = true;
                break;
            }
            double q = -gd * t * t / (2 * (f2 - f - gd * t));
            t = max(.1 * t, min(.5 * t, q));
        }
        if (!ok) {
            if (!cnt)
                break;
            cnt = 0;
            continue;
        }
        for (int i = 0; i < n; i++)
            g2[i] *= C[i];
        int c = cnt % M;
        double sy = 0, ss = 0, yy = 0;
        for (int i = 0; i < n; i++) {
            s[c][i] = (w[i] - v[i]) / C[i];
            y[c][i] = g2[i] - g[i];
            sy += s[c][i] * y[c][i];
            ss += s[c][i] * s[c][i];
            yy += y[c][i] * y[c][i];
        }
        double df = f - f2;
        v = w;
        g = g2;
        f = f2;
        if (sy > 1e-12 * sqrt(ss * yy)) {
            rho[c] = 1 / sy;
            cnt++;
        }
        if (verb && it % 50 == 0)
            printf("   it %d f %.6e\n", it, f), fflush(stdout);
        if (S.shift(v) > lim)
            break;
        if (df < ftol * f) {
            if (++slow > 25)
                break;
        } else
            slow = 0;
    }
    return f;
}
