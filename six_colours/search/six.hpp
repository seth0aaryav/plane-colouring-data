// six.hpp (made by mk6.py from gap.hpp): doubly periodic colourings of the whole plane with k colours avoiding distance
// 1 and one more colour (gap faces, cl = -1) avoiding distance d6. OBJ 0: only the violation E; 1: maximise d6; 2:
// minimise d6. Period vectors U = (G0,G1) and W = (G2,G3), both free. A step along U keeps the colours, a step along W
// adds s to every colour (mod k). Planar map on the torus: half-edges h (twin h^1), org, nxt (next around the face on
// the left), (wa,wb) = periods between the stored ends, cl[h] = colour of the face on the left of h, seen from the
// stored place of org[h]; -1 = gap (no conditions). Conditions for coloured tiles: diameter <= 1, and distance >= 1
// between tiles of the same colour (all translates). Objective: E - mu * covered, E = sum of squared violations at
// sample points. Limit mu -> 0 of the blank fraction is estimated by blank + 2E/mu.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>
using namespace std;
static mt19937_64 rg;
static double U01() { return (rg() >> 11) * 0x1p-53; }
static double RU(double a, double b) { return a + (b - a) * U01(); }
static inline int md(int a, int n) {
    a %= n;
    return a < 0 ? a + n : a;
}
typedef pair<double, double> pt;
static long SOLVES = 0, EVALS = 0;
static double MAR = 0;
static int OBJ = 0;
static double TEN = 1e-8; // tension coefficient
static double KAP = 2e-4; // weak tension that keeps free borders smooth; 0 for final values

struct Foam {
    int k = 5, s = 1;
    double d6 = .6;
    double G[4] = {0, 0, 0, 0};
    vector<int> org, nxt, wa, wb, cl;
    vector<double> x, y;
    vector<char> vt, dead;
    vector<vector<pt>> P; // P: interior points of edge e in the frame of org[2e]
    int ne() const { return dead.size(); }
    int nh() const { return 2 * dead.size(); }
    double sx(int a, int b) const { return a * G[0] + b * G[2]; }
    double sy(int a, int b) const { return a * G[1] + b * G[3]; }
    double det() const { return G[0] * G[3] - G[1] * G[2]; }
    int cs(int c, int b) const { return c < 0 ? c : md(c + s * b, k); }
    bool ok(int h) const { return !dead[h / 2]; }
    int prv(int h) const {
        int p = h;
        for (int i = 0; i < 4000; i++) {
            if (nxt[p] == h)
                return p;
            p = nxt[p];
        }
        return -1;
    }
    int sides(int h) const {
        int p = h, n = 0;
        do {
            p = nxt[p];
            n++;
        } while (p != h && n < 4000);
        return n;
    }
    int newV(double a, double b) {
        for (size_t i = 0; i < vt.size(); i++)
            if (vt[i]) {
                vt[i] = 0;
                x[i] = a;
                y[i] = b;
                return i;
            }
        vt.push_back(0);
        x.push_back(a);
        y.push_back(b);
        return vt.size() - 1;
    }
    int newE() {
        for (int e = 0; e < ne(); e++)
            if (dead[e]) {
                dead[e] = 0;
                P[e].clear();
                for (int i = 0; i < 2; i++)
                    wa[2 * e + i] = wb[2 * e + i] = 0;
                return e;
            }
        int e = ne();
        dead.push_back(0);
        P.emplace_back();
        for (int i = 0; i < 2; i++)
            org.push_back(-1), nxt.push_back(-1), wa.push_back(0), wb.push_back(0), cl.push_back(-1);
        return e;
    }
    vector<pt> line(int h) const { // all points of h in the frame of org[h]
        vector<pt> L;
        int e = h / 2, z = org[h ^ 1];
        double dx = sx(wa[h], wb[h]), dy = sy(wa[h], wb[h]);
        L.push_back({x[org[h]], y[org[h]]});
        if (h & 1)
            for (int i = (int)P[e].size() - 1; i >= 0; i--)
                L.push_back({P[e][i].first + dx, P[e][i].second + dy});
        else
            for (auto &p : P[e])
                L.push_back(p);
        L.push_back({x[z] + dx, y[z] + dy});
        return L;
    }
    void setInner(int h, const vector<pt> &Q) {
        int e = h / 2;
        if (!(h & 1)) {
            P[e] = Q;
            return;
        }
        double dx = sx(wa[h], wb[h]), dy = sy(wa[h], wb[h]);
        P[e].clear();
        for (int i = (int)Q.size() - 1; i >= 0; i--)
            P[e].push_back({Q[i].first - dx, Q[i].second - dy});
    }
    double len(int e) const {
        auto L = line(2 * e);
        double l = 0;
        for (size_t i = 1; i < L.size(); i++)
            l += hypot(L[i].first - L[i - 1].first, L[i].second - L[i - 1].second);
        return l;
    }
    void regauge(int v, int da, int db) {
        if (!da && !db)
            return;
        double dx = sx(da, db), dy = sy(da, db);
        x[v] += dx;
        y[v] += dy;
        for (int h = 0; h < nh(); h++)
            if (ok(h) && org[h] == v) {
                cl[h] = cs(cl[h], db);
                if (org[h ^ 1] != v) {
                    wa[h] += da;
                    wb[h] += db;
                    wa[h ^ 1] = -wa[h];
                    wb[h ^ 1] = -wb[h];
                }
                if (!(h & 1))
                    for (auto &p : P[h / 2])
                        p.first += dx, p.second += dy;
            }
    }
    bool check() const { // all invariants of the structure
        int V = 0, E = 0, Fc = 0;
        for (char c : vt)
            V += !c;
        for (int e = 0; e < ne(); e++)
            E += !dead[e];
        vector<char> seen(nh(), 0), into(nh(), 0);
        for (int h = 0; h < nh(); h++)
            if (ok(h)) {
                if (vt[org[h]] || dead[nxt[h] / 2] || org[nxt[h]] != org[h ^ 1] || wa[h] != -wa[h ^ 1] ||
                    wb[h] != -wb[h ^ 1] || into[nxt[h]])
                    return false;
                into[nxt[h]] = 1;
                if (cl[nxt[h]] != cs(cl[h], -wb[h]))
                    return false;
                if (cl[h] >= 0 && cs(cl[h ^ 1], wb[h]) == cl[h])
                    return false;
            }
        for (int h0 = 0; h0 < nh(); h0++)
            if (ok(h0) && !seen[h0]) {
                int h = h0, a = 0, b = 0;
                do {
                    seen[h] = 1;
                    a += wa[h];
                    b += wb[h];
                    h = nxt[h];
                } while (h != h0);
                if (a || b)
                    return false;
                Fc++;
            }
        return V - E + Fc == 0;
    }
    vector<vector<pt>> faces(vector<int> *c = nullptr, vector<int> *rep = nullptr) const {
        vector<vector<pt>> R;
        vector<char> seen(nh(), 0);
        for (int h0 = 0; h0 < nh(); h0++)
            if (ok(h0) && !seen[h0]) {
                int h = h0, a = 0, b = 0;
                vector<pt> q;
                do {
                    seen[h] = 1;
                    auto L = line(h);
                    double dx = sx(a, b), dy = sy(a, b);
                    for (size_t i = 0; i + 1 < L.size(); i++)
                        q.push_back({L[i].first + dx, L[i].second + dy});
                    a += wa[h];
                    b += wb[h];
                    h = nxt[h];
                } while (h != h0);
                R.push_back(q);
                if (c)
                    c->push_back(cl[h0]);
                if (rep)
                    rep->push_back(h0);
            }
        return R;
    }
};
static double parea(const vector<pt> &q) {
    double A = 0;
    for (size_t i = 0, n = q.size(); i < n; i++) {
        auto &a = q[i], &b = q[(i + 1) % n];
        A += a.first * b.second - a.second * b.first;
    }
    return A / 2;
}
static bool cross4(pt a, pt b, pt c, pt d) {
    auto o = [](pt p, pt q, pt r) {
        return (q.first - p.first) * (r.second - p.second) - (q.second - p.second) * (r.first - p.first);
    };
    double u = o(a, b, c), v = o(a, b, d), w = o(c, d, a), z = o(c, d, b);
    return u * v < 0 && w * z < 0;
}
static double blank(const Foam &F) {
    vector<int> c;
    auto R = F.faces(&c);
    double A = 0;
    for (size_t i = 0; i < R.size(); i++)
        if (c[i] >= 0)
            A += parea(R[i]);
    return 1 - A / F.det();
}
static bool sane(const Foam &F, double tol = 1e-5,
                 bool strict = false) { // positive areas, no polygon crosses itself by more than tol
    vector<int> c;
    auto R = F.faces(&c);
    if (F.det() <= 0)
        return false;
    for (size_t f = 0; f < R.size(); f++) {
        auto &q = R[f];
        double A = parea(q);
        if (A < -tol || (c[f] >= 0 && A < .02))
            return false;
        int n = q.size();
        for (int i = 0; i < n; i++)
            for (int j = i + 2; j < n; j++) {
                if (!i && j == n - 1)
                    continue;
                if (cross4(q[i], q[(i + 1) % n], q[j], q[(j + 1) % n])) {
                    if (strict)
                        return false;
                    vector<pt> a(q.begin() + i + 1, q.begin() + j + 1);
                    double l = fabs(parea(a)), t = fabs(A - parea(a));
                    if (min(l, t) > tol)
                        return false;
                }
            }
    }
    return true;
}
static double crossing(const Foam &F) { // area counted wrongly (share of the cell): tiles that cross themselves, and
                                        // gap borders lying inside another tile; 9 = unusable
    vector<int> c, rep;
    auto R = F.faces(&c, &rep);
    double D = F.det(), s = 0;
    if (D <= 0)
        return 9;
    for (size_t f = 0; f < R.size(); f++) {
        auto &q = R[f];
        double A = parea(q);
        int n = q.size();
        if (c[f] >= 0 && A < .02)
            return 9;
        if (A < 0)
            s -= 3 * A;
        if (c[f] >= 0) {
            for (int i = 0; i < n; i++)
                for (int j = i + 2; j < n; j++) {
                    if (!i && j == n - 1)
                        continue;
                    if (cross4(q[i], q[(i + 1) % n], q[j], q[(j + 1) % n])) {
                        vector<pt> a(q.begin() + i + 1, q.begin() + j + 1);
                        s += min(fabs(parea(a)), fabs(A - parea(a)));
                    }
                }
            continue;
        }
        vector<int> st;
        int h = rep[f], p = 0;
        do {
            st.push_back(p);
            p += F.P[h / 2].size() + 1;
            h = F.nxt[h];
        } while (h != rep[f]);
        st.push_back(n);
        int m = st.size() - 1;
        for (int a = 0; a < m; a++)
            for (int i = st[a]; i < st[a + 1]; i++)
                for (int j = 0; j < m; j++) {
                    if (j == a || (i == st[a] && (j == (a + m - 1) % m)))
                        continue;
                    double best = .0225, dep = 0;
                    int o = (i + 1) % n;
                    for (int k = st[j]; k < st[j + 1]; k++) {
                        auto &u = q[k], &w = q[(k + 1) % n];
                        double ex = w.first - u.first, ey = w.second - u.second, l = ex * ex + ey * ey + 1e-18,
                               ux = q[i].first - u.first, uy = q[i].second - u.second, t = (ux * ex + uy * ey) / l;
                        if (t <= 0 || t >= 1) {
                            t = t <= 0 ? 0 : 1;
                            double d = pow(ux - t * ex, 2) + pow(uy - t * ey, 2);
                            if (d < best)
                                best = d, dep = 0;
                            continue;
                        }
                        double z = (ex * uy - ey * ux) / sqrt(l);
                        if (z * z < best)
                            best = z * z, dep = z < 0 ? -z : 0;
                    }
                    s += dep * hypot(q[o].first - q[i].first, q[o].second - q[i].second);
                }
    }
    return s / D;
}
static void saveMap(const string &f, const Foam &F, double r) {
    ofstream o(f);
    o.precision(15);
    vector<int> tv(F.vt.size(), -1), te(F.ne(), -1);
    int nv = 0, ne = 0;
    for (size_t i = 0; i < F.vt.size(); i++)
        if (!F.vt[i])
            tv[i] = nv++;
    for (int e = 0; e < F.ne(); e++)
        if (!F.dead[e])
            te[e] = ne++;
    o << F.k << " " << F.s << " " << F.G[0] << " " << F.G[1] << " " << F.G[2] << " " << F.G[3] << " " << nv << " " << ne
      << "\n";
    for (size_t i = 0; i < F.vt.size(); i++)
        if (!F.vt[i])
            o << F.x[i] << " " << F.y[i] << "\n";
    auto H = [&](int h) { return 2 * te[h / 2] + (h & 1); };
    for (int e = 0; e < F.ne(); e++)
        if (!F.dead[e]) {
            int h = 2 * e;
            o << tv[F.org[h]] << " " << tv[F.org[h ^ 1]] << " " << F.wa[h] << " " << F.wb[h] << " " << F.cl[h] << " "
              << F.cl[h ^ 1] << " " << H(F.nxt[h]) << " " << H(F.nxt[h ^ 1]) << " " << F.P[e].size();
            for (auto &p : F.P[e])
                o << " " << p.first << " " << p.second;
            o << "\n";
        }
    o << "# value " << r << " d " << F.d6 << "\n";
}
static bool loadMap(const string &f, Foam &F) {
    ifstream i(f);
    int nv, ne;
    if (!(i >> F.k >> F.s >> F.G[0] >> F.G[1] >> F.G[2] >> F.G[3] >> nv >> ne))
        return false;
    F.x.resize(nv);
    F.y.resize(nv);
    F.vt.assign(nv, 0);
    for (int a = 0; a < nv; a++)
        i >> F.x[a] >> F.y[a];
    F.org.resize(2 * ne);
    F.nxt.resize(2 * ne);
    F.wa.resize(2 * ne);
    F.wb.resize(2 * ne);
    F.cl.resize(2 * ne);
    F.dead.assign(ne, 0);
    F.P.assign(ne, {});
    for (int e = 0; e < ne; e++) {
        int h = 2 * e, n;
        i >> F.org[h] >> F.org[h + 1] >> F.wa[h] >> F.wb[h] >> F.cl[h] >> F.cl[h + 1] >> F.nxt[h] >> F.nxt[h + 1] >> n;
        F.wa[h + 1] = -F.wa[h];
        F.wb[h + 1] = -F.wb[h];
        F.P[e].resize(n);
        for (auto &p : F.P[e])
            i >> p.first >> p.second;
    }
    if (!i)
        return false;
    string t;
    double r;
    i >> t >> t >> r >> t >> F.d6;
    if (!(F.d6 > .01))
        F.d6 = .6;
    return F.check();
}
static vector<pt> spread(const vector<pt> &L, int n) { // n interior points at equal steps along the polyline
    vector<double> c(1, 0);
    for (size_t i = 1; i < L.size(); i++)
        c.push_back(c.back() + hypot(L[i].first - L[i - 1].first, L[i].second - L[i - 1].second));
    vector<pt> r;
    size_t j = 1;
    for (int i = 1; i <= n; i++) {
        double t = c.back() * i / (n + 1);
        while (j + 1 < L.size() && c[j] < t)
            j++;
        double f = c[j] > c[j - 1] ? (t - c[j - 1]) / (c[j] - c[j - 1]) : 0;
        r.push_back({L[j - 1].first + f * (L[j].first - L[j - 1].first),
                     L[j - 1].second + f * (L[j].second - L[j - 1].second)});
    }
    return r;
}
static void resample(Foam &F, double delta) {
    for (int e = 0; e < F.ne(); e++)
        if (!F.dead[e]) {
            double l = F.len(e);
            int n = min(400, max(1, (int)ceil(l / delta) - 1));
            F.P[e] = spread(F.line(2 * e), n);
        }
}

struct Sys {
    int n = 0, iG = 0, nt = 0;
    vector<int> pv, pe, off, id, sa, sb, tc, rep;
    struct SP {
        int a, b, c, wa, wb;
    };
    vector<SP> sp;
    struct TE {
        int a, b, wa, wb;
        double f;
    };
    vector<TE> te;
    struct Q {
        int p, a, b;
    };
    struct NI {
        int u, v, wa, wb;
        double dx, dy;
        Q q[4];
    };
    vector<NI> ni;
    struct GP {
        Q q;
        int s;
        bool c;
    };
    vector<GP> gp;
    vector<int> goff, gso, gsf; // gap points in order; sides of gap g are gsf[g]..gsf[g+1]-1, side j starts at gso[j]
    vector<double> PX, PY, QX, QY;
    struct TP {
        int s, t, a, b;
        bool near;
    };
    vector<TP> tp;
    int k = 5, sh = 1;
    vector<double> XT, YT, HX, HY, cx, cy, rd;
    double cov = 0, dt = 1;
    Q along(const Foam &F, int h, int i) const {
        int e = h / 2, m = F.P[e].size();
        if (i == m + 1)
            return {pv[F.org[h ^ 1]], F.wa[h], F.wb[h]};
        if (h & 1)
            return {pe[e] + m - i, F.wa[h], F.wb[h]};
        return {pe[e] + i - 1, 0, 0};
    }
    void build(const Foam &F, vector<double> &v) {
        k = F.k;
        sh = F.s;
        v.clear();
        pv.assign(F.vt.size(), -1);
        pe.assign(F.ne(), -1);
        n = 0;
        for (size_t i = 0; i < F.vt.size(); i++)
            if (!F.vt[i]) {
                pv[i] = n++;
                v.push_back(F.x[i]);
                v.push_back(F.y[i]);
            }
        for (int e = 0; e < F.ne(); e++)
            if (!F.dead[e]) {
                pe[e] = n;
                for (auto &p : F.P[e]) {
                    n++;
                    v.push_back(p.first);
                    v.push_back(p.second);
                }
            }
        iG = v.size();
        for (double g : F.G)
            v.push_back(g);
        v.push_back(F.d6);
        vector<char> seen(F.nh(), 0);
        for (int h0 = 0; h0 < F.nh(); h0++)
            if (F.ok(h0) && !seen[h0]) {
                int h = h0, a = 0, b = 0;
                bool tile = F.cl[h0] >= 0;
                off.push_back(id.size()), tc.push_back(F.cl[h0]), rep.push_back(h0), nt++;
                if (!tile)
                    goff.push_back(gp.size()), gsf.push_back(gso.size());
                do {
                    seen[h] = 1;
                    int e = h / 2, m = F.P[e].size();
                    {
                        id.push_back(pv[F.org[h]]);
                        sa.push_back(a);
                        sb.push_back(b);
                        for (int i = 1; i <= m; i++) {
                            Q q = along(F, h, i);
                            id.push_back(q.p);
                            sa.push_back(a + q.a);
                            sb.push_back(b + q.b);
                        }
                    }
                    if (!tile) {
                        gso.push_back(gp.size());
                        int j = gso.size() - 1;
                        for (int i = 0; i <= m; i++) {
                            Q q = i ? along(F, h, i) : Q{pv[F.org[h]], 0, 0};
                            q.a += a;
                            q.b += b;
                            gp.push_back({q, j, i == 0});
                        }
                    }
                    a += F.wa[h];
                    b += F.wb[h];
                    h = F.nxt[h];
                } while (h != h0);
            }
        off.push_back(id.size());
        goff.push_back(gp.size());
        gsf.push_back(gso.size());
        gso.push_back(gp.size());
        PX.resize(gp.size());
        PY.resize(gp.size());
        QX.resize(gp.size());
        QY.resize(gp.size());
        for (int e = 0; e < F.ne(); e++)
            if (!F.dead[e]) {
                int h = 2 * e, m = F.P[e].size(), u = pv[F.org[h]], z = pv[F.org[h + 1]];
                for (int i = 0; i < m; i++)
                    sp.push_back({i ? pe[e] + i - 1 : u, pe[e] + i, i + 1 < m ? pe[e] + i + 1 : z,
                                  i + 1 < m ? 0 : F.wa[h], i + 1 < m ? 0 : F.wb[h]});
                for (int i = 0; i <= m; i++)
                    te.push_back({i ? pe[e] + i - 1 : u, i < m ? pe[e] + i : z, i < m ? 0 : F.wa[h],
                                  i < m ? 0 : F.wb[h], (double)(m + 1)});
                int hp = F.prv(h), t = h + 1, tq = F.prv(t);
                NI q;
                q.u = u;
                q.v = z;
                q.wa = F.wa[h];
                q.wb = F.wb[h];
                q.dx = q.dy = 0;
                q.q[0] = along(F, hp ^ 1, 1);
                q.q[1] = along(F, F.nxt[t], 1);
                q.q[2] = along(F, F.nxt[h], 1);
                q.q[3] = along(F, tq ^ 1, 1);
                for (int i = 2; i < 4; i++)
                    q.q[i].a += q.wa, q.q[i].b += q.wb;
                ni.push_back(q);
            }
        int M = id.size();
        XT.resize(M);
        YT.resize(M);
        HX.resize(M);
        HY.resize(M);
        cx.resize(nt);
        cy.resize(nt);
        rd.resize(nt);
        refresh(v);
    }
    void place(const vector<double> &v) {
        const double *g = &v[iG];
        for (int t = 0; t < nt; t++) {
            double x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
            for (int i = off[t]; i < off[t + 1]; i++) {
                double x = XT[i] = v[2 * id[i]] + sa[i] * g[0] + sb[i] * g[2],
                       y = YT[i] = v[2 * id[i] + 1] + sa[i] * g[1] + sb[i] * g[3];
                x0 = min(x0, x);
                x1 = max(x1, x);
                y0 = min(y0, y);
                y1 = max(y1, y);
            }
            cx[t] = (x0 + x1) / 2;
            cy[t] = (y0 + y1) / 2;
            double d = 0;
            for (int i = off[t]; i < off[t + 1]; i++)
                d = max(d, (XT[i] - cx[t]) * (XT[i] - cx[t]) + (YT[i] - cy[t]) * (YT[i] - cy[t]));
            rd[t] = sqrt(d);
        }
    }
    void refresh(const vector<double> &v) {
        const double d6 = v[iG + 4];
        place(v);
        const double *g = &v[iG];
        auto X = [&](const Q &q) { return v[2 * q.p] + q.a * g[0] + q.b * g[2]; };
        auto Y = [&](const Q &q) { return v[2 * q.p + 1] + q.a * g[1] + q.b * g[3]; };
        for (auto &q : ni) {
            double dx = X(q.q[2]) + X(q.q[3]) - X(q.q[0]) - X(q.q[1]),
                   dy = Y(q.q[2]) + Y(q.q[3]) - Y(q.q[0]) - Y(q.q[1]), l = hypot(dx, dy) + 1e-12;
            q.dx = dx / l;
            q.dy = dy / l;
        }
        tp.clear();
        double D = fabs(g[0] * g[3] - g[1] * g[2]) + 1e-9, nu = hypot(g[0], g[1]), nw = hypot(g[2], g[3]);
        for (int s = 0; s < nt; s++)
            for (int t = 0; t <= s; t++) {
                if ((tc[s] < 0) != (tc[t] < 0))
                    continue;
                const double lim = tc[s] < 0 ? d6 : 1;
                double q = lim + .15 + rd[s] + rd[t], ex = cx[s] - cx[t], ey = cy[s] - cy[t],
                       a0 = (ex * g[3] - ey * g[2]) / D, b0 = (g[0] * ey - g[1] * ex) / D;
                int ra = (int)ceil(q * nw / D), rb = (int)ceil(q * nu / D);
                for (int b = (int)floor(b0) - rb; b <= (int)ceil(b0) + rb; b++) {
                    if (tc[s] >= 0 && md(tc[t] + sh * b - tc[s], k))
                        continue;
                    for (int a = (int)floor(a0) - ra; a <= (int)ceil(a0) + ra; a++) {
                        if (s == t && (b < 0 || (b == 0 && a <= 0)))
                            continue;
                        double ox = a * g[0] + b * g[2], oy = a * g[1] + b * g[3];
                        if (hypot(ex - ox, ey - oy) > q)
                            continue;
                        double lo = 9, hi = 0;
                        for (int i = off[s]; i < off[s + 1]; i += 2)
                            for (int j = off[t]; j < off[t + 1]; j += 2) {
                                double d = hypot(XT[i] - XT[j] - ox, YT[i] - YT[j] - oy);
                                lo = min(lo, d);
                                hi = max(hi, d);
                            }
                        tp.push_back({s, t, a, b, hi - lim < lim - lo});
                    }
                }
            }
    }
    double eval(const vector<double> &v, vector<double> &g, double mu, double &E) {
        EVALS++;
        place(v);
        const double *L = &v[iG];
        fill(g.begin(), g.end(), 0.);
        double *gl = &g[iG];
        const double d6 = v[iG + 4];
        double gd = 0;
        E = 0;
        dt = L[0] * L[3] - L[1] * L[2];
        if (dt < .05) {
            E = 1e3;
            return 1e3;
        }
        fill(HX.begin(), HX.end(), 0.);
        fill(HY.begin(), HY.end(), 0.);
        if (d6 < .02) {
            E = 1e3;
            return 1e3;
        }
        for (int t = 0; t < nt; t++) {
            const double lim = (tc[t] < 0 ? d6 : 1) - MAR, lm2 = lim * lim;
            if (2 * rd[t] > lim)
                for (int i = off[t]; i < off[t + 1]; i++) {
                    double x = XT[i], y = YT[i], hx = 0, hy = 0;
                    for (int j = i + 1; j < off[t + 1]; j++) {
                        double dx = x - XT[j], dy = y - YT[j], d = dx * dx + dy * dy;
                        if (d > lm2) {
                            d = sqrt(d);
                            double z = d - lim;
                            E += z * z;
                            if (tc[t] < 0)
                                gd -= 2 * z;
                            z *= 2 / d;
                            hx += z * dx;
                            hy += z * dy;
                            HX[j] -= z * dx;
                            HY[j] -= z * dy;
                        }
                    }
                    HX[i] += hx;
                    HY[i] += hy;
                }
        }
        for (auto &p : tp) {
            const bool six = tc[p.s] < 0;
            const double lim = (six ? d6 : 1) + (p.near ? -MAR : MAR), lm2 = lim * lim;
            double ox = p.a * L[0] + p.b * L[2], oy = p.a * L[1] + p.b * L[3],
                   D = hypot(cx[p.s] - cx[p.t] - ox, cy[p.s] - cy[p.t] - oy), Sx = 0, Sy = 0;
            if (p.near) {
                if (D + rd[p.s] + rd[p.t] <= lim)
                    continue;
            } else if (D - rd[p.s] - rd[p.t] >= lim)
                continue;
            for (int i = off[p.s]; i < off[p.s + 1]; i++) {
                double x = XT[i] - ox, y = YT[i] - oy, hx = 0, hy = 0;
                if (p.near) {
                    for (int j = off[p.t]; j < off[p.t + 1]; j++) {
                        double dx = x - XT[j], dy = y - YT[j], d = dx * dx + dy * dy;
                        if (d > lm2) {
                            d = sqrt(d);
                            double z = d - lim;
                            E += z * z;
                            if (six)
                                gd -= 2 * z;
                            z *= 2 / d;
                            hx += z * dx;
                            hy += z * dy;
                            HX[j] -= z * dx;
                            HY[j] -= z * dy;
                        }
                    }
                } else {
                    double ex = x - cx[p.t], ey = y - cy[p.t];
                    if (ex * ex + ey * ey >= (lim + rd[p.t]) * (lim + rd[p.t]))
                        continue;
                    for (int j = off[p.t]; j < off[p.t + 1]; j++) {
                        double dx = x - XT[j], dy = y - YT[j], d = dx * dx + dy * dy;
                        if (d < lm2) {
                            d = sqrt(d) + 1e-12;
                            double z = lim - d;
                            E += z * z;
                            if (six)
                                gd += 2 * z;
                            z *= -2 / d;
                            hx += z * dx;
                            hy += z * dy;
                            HX[j] -= z * dx;
                            HY[j] -= z * dy;
                        }
                    }
                }
                HX[i] += hx;
                HY[i] += hy;
                Sx += hx;
                Sy += hy;
            }
            gl[0] -= p.a * Sx;
            gl[1] -= p.a * Sy;
            gl[2] -= p.b * Sx;
            gl[3] -= p.b * Sy;
        }
        for (size_t i = 0; i < id.size(); i++) {
            g[2 * id[i]] += HX[i];
            g[2 * id[i] + 1] += HY[i];
            gl[0] += sa[i] * HX[i];
            gl[1] += sa[i] * HY[i];
            gl[2] += sb[i] * HX[i];
            gl[3] += sb[i] * HY[i];
        }
        auto add = [&](int p, int a, int b, double fx, double fy) {
            g[2 * p] += fx;
            g[2 * p + 1] += fy;
            gl[0] += a * fx;
            gl[1] += a * fy;
            gl[2] += b * fx;
            gl[3] += b * fy;
        };
        double ten = 0;
        if (TEN > 0)
            for (auto &s : te) {
                double x = v[2 * s.b] + s.wa * L[0] + s.wb * L[2] - v[2 * s.a],
                       y = v[2 * s.b + 1] + s.wa * L[1] + s.wb * L[3] - v[2 * s.a + 1], q = TEN * s.f;
                ten += q * (x * x + y * y);
                q *= 2;
                add(s.b, s.wa, s.wb, q * x, q * y);
                add(s.a, 0, 0, -q * x, -q * y);
            }
        for (auto &s : sp) {
            double ux = v[2 * s.b] - v[2 * s.a], uy = v[2 * s.b + 1] - v[2 * s.a + 1],
                   wx = v[2 * s.c] + s.wa * L[0] + s.wb * L[2] - v[2 * s.b],
                   wy = v[2 * s.c + 1] + s.wa * L[1] + s.wb * L[3] - v[2 * s.b + 1],
                   q = wx * wx + wy * wy - ux * ux - uy * uy;
            E += q * q;
            q *= 4;
            add(s.c, s.wa, s.wb, q * wx, q * wy);
            add(s.b, 0, 0, -q * (wx + ux), -q * (wy + uy));
            add(s.a, 0, 0, q * ux, q * uy);
        }
        for (auto &q : ni) {
            double z = (v[2 * q.v] + q.wa * L[0] + q.wb * L[2] - v[2 * q.u]) * q.dx +
                       (v[2 * q.v + 1] + q.wa * L[1] + q.wb * L[3] - v[2 * q.u + 1]) * q.dy;
            if (z < 0) {
                E += 4 * z * z;
                z *= 8;
                add(q.v, q.wa, q.wb, z * q.dx, z * q.dy);
                add(q.u, 0, 0, -z * q.dx, -z * q.dy);
            }
        }
        for (size_t i = 0; i < gp.size(); i++) {
            auto &q = gp[i].q;
            PX[i] = v[2 * q.p] + q.a * L[0] + q.b * L[2];
            PY[i] = v[2 * q.p + 1] + q.a * L[1] + q.b * L[3];
            QX[i] = QY[i] = 0;
        }
        for (size_t G = 0; G + 1 < goff.size();
             G++) { // no border point of a gap may lie inside a tile on another side of the gap
            int p0 = goff[G], p1 = goff[G + 1], s0 = gsf[G], s1 = gsf[G + 1];
            for (int i = p0; i < p1; i++)
                for (int j = s0; j < s1; j++) {
                    if (gp[i].s == j || (gp[i].c && (gp[i].s == j + 1 || (gp[i].s == s0 && j == s1 - 1))))
                        continue;
                    int e1 = j + 1 < s1 ? gso[j + 1] : p1;
                    double best = .0064, bt = 0;
                    int bk = -1;
                    for (int q = gso[j]; q < e1; q++) {
                        int r = q + 1 == p1 ? p0 : q + 1;
                        double ux = PX[i] - PX[q], uy = PY[i] - PY[q], ex = PX[r] - PX[q], ey = PY[r] - PY[q],
                               l = ex * ex + ey * ey + 1e-18, t = (ux * ex + uy * ey) / l;
                        t = t < 0 ? 0 : t > 1 ? 1 : t;
                        ux -= t * ex;
                        uy -= t * ey;
                        double d = ux * ux + uy * uy;
                        if (d < best)
                            best = d, bt = t, bk = q;
                    }
                    if (bk < 0 || bt <= 0 || bt >= 1)
                        continue;
                    int r = bk + 1 == p1 ? p0 : bk + 1;
                    double ex = PX[r] - PX[bk], ey = PY[r] - PY[bk], l = sqrt(ex * ex + ey * ey) + 1e-12,
                           d = (ex * (PY[i] - PY[bk]) - ey * (PX[i] - PX[bk])) / l;
                    if (d >= 0)
                        continue;
                    E += d * d;
                    double z = 2 * d, nx = -ey / l * z, ny = ex / l * z;
                    QX[i] += nx;
                    QY[i] += ny;
                    QX[bk] -= (1 - bt) * nx;
                    QY[bk] -= (1 - bt) * ny;
                    QX[r] -= bt * nx;
                    QY[r] -= bt * ny;
                }
        }
        for (size_t i = 0; i < gp.size(); i++)
            if (QX[i] != 0 || QY[i] != 0)
                add(gp[i].q.p, gp[i].q.a, gp[i].q.b, QX[i], QY[i]);
        g[iG + 4] = OBJ == 0 ? 0 : gd + (OBJ == 1 ? -mu : mu);
        return E + ten + (OBJ == 0 ? 0 : OBJ == 1 ? -mu * d6 : mu * d6);
    }
    void back(Foam &F, const vector<double> &v) {
        for (size_t i = 0; i < F.vt.size(); i++)
            if (!F.vt[i])
                F.x[i] = v[2 * pv[i]], F.y[i] = v[2 * pv[i] + 1];
        for (int e = 0; e < F.ne(); e++)
            if (!F.dead[e])
                for (size_t i = 0; i < F.P[e].size(); i++)
                    F.P[e][i] = {v[2 * (pe[e] + i)], v[2 * (pe[e] + i) + 1]};
        for (int i = 0; i < 4; i++)
            F.G[i] = v[iG + i];
        F.d6 = v[iG + 4];
    }
};
static double lbfgs(Sys &S, vector<double> &v, double mu, int maxit, double gt, double &E) {
    const int M = 16;
    int n = v.size();
    static thread_local vector<vector<double>> s, y;
    s.assign(M, vector<double>(n));
    y.assign(M, vector<double>(n));
    vector<double> rho(M), al(M), g(n), g2(n), d(n), w(n);
    double f = S.eval(v, g, mu, E);
    int cnt = 0;
    for (int it = 0; it < maxit; it++) {
        double gn = 0;
        for (double q : g)
            gn = max(gn, fabs(q));
        if (gn < gt)
            break;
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
        } else
            for (double &z : d)
                z *= .2;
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
            gd += g[i] * d[i], mx = max(mx, fabs(d[i]));
        if (gd >= 0) {
            if (!cnt)
                break;
            cnt = 0;
            continue;
        }
        double t = mx > .03 ? .03 / mx : 1, f2 = 0, E2 = 0;
        bool ok = false;
        for (int ls = 0; ls < 25; ls++) {
            for (int i = 0; i < n; i++)
                w[i] = v[i] + t * d[i];
            f2 = S.eval(w, g2, mu, E2);
            if (f2 <= f + 1e-4 * t * gd + 1e-17) {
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
        int c = cnt % M;
        double sy = 0, ss = 0;
        for (int i = 0; i < n; i++) {
            s[c][i] = w[i] - v[i];
            y[c][i] = g2[i] - g[i];
            sy += s[c][i] * y[c][i];
            ss += s[c][i] * s[c][i];
        }
        v = w;
        g = g2;
        f = f2;
        E = E2;
        if (sy > 1e-10 * ss) {
            rho[c] = 1 / sy;
            cnt++;
        }
    }
    return f;
}
static vector<double> TE;
static vector<int> TR; // violation of every face and one half-edge of it, after solveE
static double solveE(Foam &F, double delta, double cut = 1e9, int blocks = 10, int its = 150) { // violation at fixed d6
    SOLVES++;
    int o = OBJ;
    OBJ = 0;
    resample(F, delta);
    Sys S;
    vector<double> v;
    S.build(F, v);
    double E = 0, last = 1e9;
    for (int b = 0; b < blocks; b++) {
        lbfgs(S, v, 0, its, 1e-9, E);
        if (S.dt < .06) {
            E = 9;
            break;
        }
        S.refresh(v);
        if (E < 1e-13)
            break;
        if (b >= 1 && E > 4 * cut)
            break;
        if (b >= 3 && E > 1.5 * cut)
            break;
        if (E > last * .99)
            break;
        last = E;
    }
    S.back(F, v);
    OBJ = o;
    TE.assign(S.nt, 0);
    TR = S.rep;
    if (E < 9) {
        double d6 = F.d6;
        S.place(v);
        const double *L = &v[S.iG];
        for (int t = 0; t < S.nt; t++) {
            double lim = S.tc[t] < 0 ? d6 : 1;
            for (int i = S.off[t]; i < S.off[t + 1]; i++)
                for (int j = i + 1; j < S.off[t + 1]; j++) {
                    double d = hypot(S.XT[i] - S.XT[j], S.YT[i] - S.YT[j]) - lim;
                    if (d > 0)
                        TE[t] += d * d;
                }
        }
        for (auto &p : S.tp) {
            double lim = S.tc[p.s] < 0 ? d6 : 1, ox = p.a * L[0] + p.b * L[2], oy = p.a * L[1] + p.b * L[3];
            for (int i = S.off[p.s]; i < S.off[p.s + 1]; i++)
                for (int j = S.off[p.t]; j < S.off[p.t + 1]; j++) {
                    double d = hypot(S.XT[i] - S.XT[j] - ox, S.YT[i] - S.YT[j] - oy) - lim;
                    if (!p.near)
                        d = -d;
                    if (d > 0)
                        TE[p.s] += d * d / 2, TE[p.t] += d * d / 2;
                }
        }
    }
    return E;
}
static double solveD(Foam &F, double delta, double mu, int blocks = 12,
                     int its = 300) { // best d6 of the arrangement (OBJ 1: largest, 2: smallest), limit mu -> 0
    SOLVES++;
    resample(F, delta);
    Sys S;
    vector<double> v;
    S.build(F, v);
    double E = 0, last = 9, r = 9;
    for (int b = 0; b < blocks; b++) {
        lbfgs(S, v, mu, its, mu * 1e-5, E);
        if (S.dt < .06)
            return OBJ == 1 ? 0 : 9;
        S.refresh(v);
        r = v[S.iG + 4] + (OBJ == 1 ? -2 : 2) * E / mu;
        if (fabs(r - last) < 1e-7)
            break;
        last = r;
    }
    S.back(F, v);
    return r;
}

// ---------- changes of the arrangement; on "false" the map may be damaged: always work on a copy ----------
static bool flip(Foam &F, int e, bool gapgap = false) {
    int h = 2 * e, t = h + 1, u = F.org[h], z = F.org[t];
    if (F.dead[e] || u == z || F.sides(h) < 4 || F.sides(t) < 4)
        return false;
    F.regauge(z, F.wa[h], F.wb[h]);
    int hn = F.nxt[h], hp = F.prv(h), tn = F.nxt[t], tp = F.prv(t), cA = F.cl[hp ^ 1], cB = F.cl[tp ^ 1];
    if (cA == cB && (cA >= 0 || !gapgap))
        return false;
    auto f1 = [&](int g) { return F.line(g)[1]; };
    pt l1 = f1(hn), l2 = f1(hp ^ 1), r1 = f1(tn), r2 = f1(tp ^ 1);
    double mx = (F.x[u] + F.x[z]) / 2, my = (F.y[u] + F.y[z]) / 2, dx = (l1.first + l2.first - r1.first - r2.first) / 2,
           dy = (l1.second + l2.second - r1.second - r2.second) / 2, q = .004 / (hypot(dx, dy) + 1e-9);
    F.nxt[hp] = hn;
    F.nxt[tp] = tn;
    F.org[hn] = u;
    F.org[tn] = z;
    F.cl[h] = cB;
    F.nxt[h] = tp ^ 1;
    F.cl[t] = cA;
    F.nxt[t] = hp ^ 1;
    F.nxt[hn ^ 1] = h;
    F.nxt[tn ^ 1] = t;
    F.x[u] = mx + q * dx;
    F.y[u] = my + q * dy;
    F.x[z] = mx - q * dx;
    F.y[z] = my - q * dy;
    F.P[e].clear();
    return true;
}
static bool dissolve(Foam &F, int v) {
    int o[3], n = 0;
    for (int h = 0; h < F.nh(); h++)
        if (F.ok(h) && F.org[h] == v) {
            if (n == 2)
                return false;
            o[n++] = h;
        }
    if (n != 2)
        return false;
    int a = o[0], b = o[1], ai = a ^ 1, bi = b ^ 1;
    if (a == bi || F.org[ai] == v || F.org[bi] == v || F.nxt[b] == ai || F.nxt[a] == bi)
        return false;
    auto L1 = F.line(ai), L2 = F.line(b);
    double dx = F.sx(F.wa[ai], F.wb[ai]), dy = F.sy(F.wa[ai], F.wb[ai]);
    vector<pt> in(L1.begin() + 1, L1.end());
    for (size_t i = 1; i + 1 < L2.size(); i++)
        in.push_back({L2[i].first + dx, L2[i].second + dy});
    int p = F.org[ai], q = F.org[bi], A = F.wa[ai] + F.wa[b], B = F.wb[ai] + F.wb[b], i1 = F.prv(ai), o1 = F.nxt[b],
        i2 = F.prv(bi), o2 = F.nxt[a], c1 = F.cl[ai], c2 = F.cl[bi], h = a & ~1;
    F.dead[b / 2] = 1;
    F.vt[v] = 1;
    F.org[h] = p;
    F.org[h + 1] = q;
    F.wa[h] = A;
    F.wb[h] = B;
    F.wa[h + 1] = -A;
    F.wb[h + 1] = -B;
    F.cl[h] = c1;
    F.cl[h + 1] = c2;
    F.P[h / 2] = in;
    F.nxt[i1] = h;
    F.nxt[h] = o1;
    F.nxt[i2] = h + 1;
    F.nxt[h + 1] = o2;
    return true;
}
static bool removeEdge(Foam &F, int e) { // joins two gaps
    int h = 2 * e, t = h + 1, u = F.org[h], z = F.org[t];
    if (F.dead[e] || F.cl[h] >= 0 || F.cl[t] >= 0 || u == z)
        return false;
    for (int g = F.nxt[h]; g != h; g = F.nxt[g])
        if (g == t)
            return false;
    int hp = F.prv(h), hn = F.nxt[h], tp = F.prv(t), tn = F.nxt[t];
    F.nxt[hp] = tn;
    F.nxt[tp] = hn;
    F.dead[e] = 1;
    return dissolve(F, u) && dissolve(F, z);
}
static bool merge(Foam &F, int e) {
    return flip(F, e, true) && (F.cl[2 * e] >= 0 || F.cl[2 * e + 1] >= 0 || removeEdge(F, e));
}                                             // two tiles let go of each other
static int splitEdge(Foam &F, int h, int i) { // new corner at the i-th inner point (1-based) along h
    auto L = F.line(h & ~1);
    int m = L.size() - 2;
    if (m < 1)
        return -1;
    if (h & 1)
        i = m + 1 - i;
    i = max(1, min(m, i));
    int e = h / 2, a = 2 * e, f = F.newE(), b = 2 * f, v = F.newV(L[i].first, L[i].second), z = F.org[a + 1],
        r = F.prv(a + 1);
    F.P[e].assign(L.begin() + 1, L.begin() + i);
    F.P[f].assign(L.begin() + i + 1, L.end() - 1);
    F.org[b] = v;
    F.org[b + 1] = z;
    F.wa[b] = F.wa[a];
    F.wb[b] = F.wb[a];
    F.wa[b + 1] = -F.wa[b];
    F.wb[b + 1] = -F.wb[b];
    F.cl[b] = F.cl[a];
    F.cl[b + 1] = F.cl[a + 1];
    F.cl[a + 1] = F.cs(F.cl[a + 1], F.wb[a]);
    F.org[a + 1] = v;
    F.wa[a] = F.wb[a] = F.wa[a + 1] = F.wb[a + 1] = 0;
    F.nxt[b] = F.nxt[a];
    F.nxt[a] = b;
    F.nxt[r] = b + 1;
    F.nxt[b + 1] = a + 1;
    return v;
}
static bool pinch(Foam &F, int h1, int i1, int h2,
                  int i2) { // two sides of a gap touch: the gap is cut in two and the tiles get a common border
    if (F.cl[h1] >= 0 || F.cl[h2] >= 0 || h1 / 2 == h2 / 2)
        return false;
    int v1 = splitEdge(F, h1, i1), v2 = splitEdge(F, h2, i2);
    if (v1 < 0 || v2 < 0)
        return false;
    auto into = [&](int v) {
        for (int h = 0; h < F.nh(); h++)
            if (F.ok(h) && F.org[h ^ 1] == v && F.cl[h] < 0)
                return h;
        return -1;
    };
    int a1 = into(v1), a2 = into(v2);
    if (a1 < 0 || a2 < 0)
        return false;
    int b1 = F.nxt[a1], b2 = F.nxt[a2], A = 0, B = 0, g = b1;
    for (int c = 0;; c++) {
        if (c > 4000)
            return false;
        A += F.wa[g];
        B += F.wb[g];
        if (g == a2)
            break;
        if (g == a1)
            return false;
        g = F.nxt[g];
    }
    int c = 2 * F.newE();
    F.org[c] = v1;
    F.org[c + 1] = v2;
    F.wa[c] = A;
    F.wb[c] = B;
    F.wa[c + 1] = -A;
    F.wb[c + 1] = -B;
    F.cl[c] = F.cl[c + 1] = -1;
    F.nxt[a1] = c;
    F.nxt[c] = b2;
    F.nxt[a2] = c + 1;
    F.nxt[c + 1] = b1;
    return flip(F, c / 2);
}
static bool insertGap(Foam &F, int v, double s = .02) {
    int c0 = -1;
    for (int h = 0; h < F.nh(); h++)
        if (F.ok(h) && F.org[h] == v) {
            c0 = h;
            break;
        }
    if (c0 < 0)
        return false;
    int o1 = F.prv(c0) ^ 1, o2 = F.prv(o1) ^ 1;
    if (F.prv(o2) != (c0 ^ 1) || F.cl[c0] < 0 || F.cl[o1] < 0 || F.cl[o2] < 0)
        return false;
    int hs[3] = {c0, o1, o2};
    pt np[3];
    for (int i = 0; i < 3; i++) {
        if (F.org[hs[i] ^ 1] == v)
            return false;
        auto L = F.line(hs[i]);
        double l = 0;
        for (size_t j = 1; j < L.size(); j++)
            l += hypot(L[j].first - L[j - 1].first, L[j].second - L[j - 1].second);
        double q = min(s, l / 4), a = 0;
        size_t j = 1;
        for (; j < L.size(); j++) {
            double d = hypot(L[j].first - L[j - 1].first, L[j].second - L[j - 1].second);
            if (a + d >= q) {
                double f = (q - a) / d;
                np[i] = {L[j - 1].first + f * (L[j].first - L[j - 1].first),
                         L[j - 1].second + f * (L[j].second - L[j - 1].second)};
                break;
            }
            a += d;
        }
        if (j >= L.size())
            return false;
        F.setInner(hs[i], vector<pt>(L.begin() + j, L.end() - 1));
    }
    int va = v, vb = F.newV(np[1].first, np[1].second), vc = F.newV(np[2].first, np[2].second);
    F.x[va] = np[0].first;
    F.y[va] = np[0].second;
    int n1 = 2 * F.newE(), n2 = 2 * F.newE(), n3 = 2 * F.newE();
    F.org[n1] = va;
    F.org[n1 + 1] = vb;
    F.org[n2] = vb;
    F.org[n2 + 1] = vc;
    F.org[n3] = vc;
    F.org[n3 + 1] = va;
    F.nxt[n1] = n2;
    F.nxt[n2] = n3;
    F.nxt[n3] = n1;
    F.cl[n1] = F.cl[n2] = F.cl[n3] = -1;
    F.cl[n1 + 1] = F.cl[c0];
    F.cl[n2 + 1] = F.cl[o1];
    F.cl[n3 + 1] = F.cl[o2];
    F.nxt[o1 ^ 1] = n1 + 1;
    F.nxt[n1 + 1] = c0;
    F.nxt[o2 ^ 1] = n2 + 1;
    F.nxt[n2 + 1] = o1;
    F.nxt[c0 ^ 1] = n3 + 1;
    F.nxt[n3 + 1] = o2;
    F.org[c0] = va;
    F.org[o1] = vb;
    F.org[o2] = vc;
    return true;
}
// ---------- pixel stage ----------
struct Pix {
    int k = 5, s = 1, n1 = 0, n2 = 0;
    double G[4];
    vector<int> c; // c = k means blank
    int at(int i, int j) const {
        int b = j >= 0 ? j / n2 : -((-j + n2 - 1) / n2), v = c[(j - b * n2) * n1 + md(i, n1)];
        return v == k ? k : md(v + s * b, k);
    }
    void set(int i, int j, int v) {
        int b = j >= 0 ? j / n2 : -((-j + n2 - 1) / n2);
        c[(j - b * n2) * n1 + md(i, n1)] = v == k ? k : md(v - s * b, k);
    }
    double anneal(int sweeps, double lam, double cost, double T0, double T1) {
        double D = G[0] * G[3] - G[1] * G[2];
        map<pair<int, int>, double> K;
        int Q = 20000;
        for (int q = 0; q < Q; q++) {
            double t = 2 * M_PI * (q + .5) / Q, x = cos(t), y = sin(t), a = (x * G[3] - y * G[2]) / D * n1,
                   b = (G[0] * y - G[1] * x) / D * n2;
            int i = floor(a), j = floor(b);
            double u = a - i, w = b - j;
            K[{i, j}] += (1 - u) * (1 - w) / Q;
            K[{i + 1, j}] += u * (1 - w) / Q;
            K[{i, j + 1}] += (1 - u) * w / Q;
            K[{i + 1, j + 1}] += u * w / Q;
        }
        struct Ke {
            int i, j;
            float w;
        };
        vector<Ke> ker;
        for (auto &q : K)
            if (q.second > 1e-6)
                ker.push_back({q.first.first, q.first.second, (float)q.second});
        int N = n1 * n2;
        vector<vector<float>> f(k + 1, vector<float>(N, 0.f));
        c.resize(N);
        auto add = [&](int p, int v, float z) {
            if (v == k)
                return;
            int y = p / n1, x = p % n1;
            for (auto &q : ker) {
                int j = y + q.j, b = 0;
                while (j < 0)
                    j += n2, b--;
                while (j >= n2)
                    j -= n2, b++;
                int i = x + q.i;
                while (i < 0)
                    i += n1;
                while (i >= n1)
                    i -= n1;
                f[md(v - s * b, k)][j * n1 + i] += z * q.w;
            }
        };
        for (int p = 0; p < N; p++)
            c[p] = rg() % k, add(p, c[p], 1);
        static const int dx[] = {1, -1, 0, 0, 1, 1, -1, -1}, dy[] = {0, 0, 1, -1, 1, -1, 1, -1};
        for (float &z : f[k])
            z = cost;
        for (int sw = 0; sw < sweeps; sw++) {
            double T = T0 * pow(T1 / T0, (double)sw / sweeps);
            for (int q = 0; q < N; q++) {
                int p = rg() % N, v = c[p], y = p / n1, x = p % n1, d;
                if (rg() % 4) {
                    int z = rg() % 4;
                    d = at(x + dx[z], y + dy[z]);
                } else
                    d = rg() % (k + 1);
                if (d == v)
                    continue;
                double de = f[d][p] - f[v][p];
                for (int z = 0; z < 8; z++) {
                    int r = at(x + dx[z], y + dy[z]);
                    de += lam * ((r == v) - (r == d));
                }
                if (de <= 0 || U01() < exp(-de / T))
                    add(p, v, -1), add(p, d, 1), c[p] = d;
            }
        }
        double e = 0;
        for (int p = 0; p < N; p++)
            e += c[p] == k ? cost : f[c[p]][p];
        return e / N;
    }
    struct Ke {
        int i, j;
        float w;
    };
    static vector<Ke> kernel(const double *G, int n1, int n2) {
        double D = G[0] * G[3] - G[1] * G[2];
        int A = (int)ceil(hypot(G[2], G[3]) / fabs(D) * n1) + 2, B = (int)ceil(hypot(G[0], G[1]) / fabs(D) * n2) + 2,
            w = 2 * A + 1;
        vector<float> K((size_t)w * (2 * B + 1), 0.f);
        const int Q = 3000;
        static vector<double> C, Sn;
        if (C.empty())
            for (int q = 0; q < Q; q++)
                C.push_back(cos(2 * M_PI * (q + .5) / Q)), Sn.push_back(sin(2 * M_PI * (q + .5) / Q));
        for (int q = 0; q < Q; q++) {
            double a = (C[q] * G[3] - Sn[q] * G[2]) / D * n1, b = (G[0] * Sn[q] - G[1] * C[q]) / D * n2;
            int i = floor(a), j = floor(b);
            float u = a - i, z = b - j;
            float *p = &K[(size_t)(j + B) * w + i + A];
            p[0] += (1 - u) * (1 - z) / Q;
            p[1] += u * (1 - z) / Q;
            p[w] += (1 - u) * z / Q;
            p[w + 1] += u * z / Q;
        }
        vector<Ke> r;
        for (int j = -B; j <= B; j++)
            for (int i = -A; i <= A; i++) {
                float z = K[(size_t)(j + B) * w + i + A];
                if (z > 1e-6f)
                    r.push_back({i, j, z});
            }
        return r;
    }
    // annealing with a cell that changes its shape: every EV sweeps a small random strain of (U,W) is tried
    double annealCell(int sweeps, double lam, double cost, double T0, double T1, int EV, double maxAspect = 6) {
        int N = n1 * n2;
        vector<vector<float>> f;
        vector<Ke> ker = kernel(G, n1, n2);
        c.resize(N);
        auto add = [&](int p, int v, float z) {
            if (v == k)
                return;
            int y = p / n1, x = p % n1;
            for (auto &q : ker) {
                int j = y + q.j, b = 0;
                while (j < 0)
                    j += n2, b--;
                while (j >= n2)
                    j -= n2, b++;
                int i = x + q.i;
                while (i < 0)
                    i += n1;
                while (i >= n1)
                    i -= n1;
                f[md(v - s * b, k)][j * n1 + i] += z * q.w;
            }
        };
        auto rebuild = [&] {
            f.assign(k + 1, vector<float>(N, 0.f));
            for (float &z : f[k])
                z = 2 * cost;
            for (int p = 0; p < N; p++)
                add(p, c[p], 1);
        };
        auto H = [&](const vector<Ke> &K) {
            double t = 0;
            vector<signed char> w;
            int nb = 0;
            for (int p = 0; p < N; p++)
                nb += c[p] == k;
            for (auto &q : K) {
                int cnt = 0;
                int j0 = md(q.j, n2), b0 = (q.j - j0) / n2, i0 = md(q.i, n1);
                for (int y = 0; y < n2; y++) {
                    int j = y + j0, b = b0;
                    if (j >= n2)
                        j -= n2, b++;
                    int sh = md(s * b, k);
                    const int *A = &c[y * n1], *B = &c[j * n1];
                    for (int x = 0; x < n1; x++) {
                        int i = x + i0;
                        if (i >= n1)
                            i -= n1;
                        int u = A[x], v = B[i];
                        if (u < k && v < k) {
                            v += sh;
                            if (v >= k)
                                v -= k;
                            cnt += u == v;
                        }
                    }
                }
                t += q.w * cnt;
            }
            return t / 2 + cost * nb;
        };
        for (int p = 0; p < N; p++)
            c[p] = rg() % k;
        rebuild();
        double h = 0, st = .03;
        static const int dx[] = {1, -1, 0, 0, 1, 1, -1, -1}, dy[] = {0, 0, 1, -1, 1, -1, 1, -1};
        for (int sw = 0; sw < sweeps; sw++) {
            double T = T0 * pow(T1 / T0, (double)sw / sweeps);
            for (int q = 0; q < N; q++) {
                int p = rg() % N, v = c[p], y = p / n1, x = p % n1, d;
                if (rg() % 4) {
                    int z = rg() % 4;
                    d = at(x + dx[z], y + dy[z]);
                } else
                    d = rg() % (k + 1);
                if (d == v)
                    continue;
                double de = f[d][p] - f[v][p];
                if (d == k || v == k)
                    de = d == k ? cost - f[v][p] : f[d][p] - cost;
                for (int z = 0; z < 8; z++) {
                    int r = at(x + dx[z], y + dy[z]);
                    de += lam * ((r == v) - (r == d));
                }
                if (de <= 0 || U01() < exp(-de / T))
                    add(p, v, -1), add(p, d, 1), c[p] = d;
            }
            if (EV && sw % EV == EV - 1 && sw > sweeps / 20) {
                double g[4], e[4];
                for (double &z : e)
                    z = st * (RU(-1, 1));
                g[0] = G[0] * (1 + e[0]) + G[1] * e[1];
                g[1] = G[0] * e[2] + G[1] * (1 + e[3]);
                g[2] = G[2] * (1 + e[0]) + G[3] * e[1];
                g[3] = G[2] * e[2] + G[3] * (1 + e[3]);
                double l1 = hypot(g[0], g[1]), l2 = hypot(g[2], g[3]), D = g[0] * g[3] - g[1] * g[2];
                if (D > .3 && l1 * l2 < 2.5 * D && l1 < maxAspect * l2 && l2 < maxAspect * l1) {
                    auto K = kernel(g, n1, n2);
                    double h0 = H(ker), h1 = H(K);
                    if (h1 <= h0 || U01() < exp(-(h1 - h0) / T)) {
                        for (int i = 0; i < 4; i++)
                            G[i] = g[i];
                        ker = K;
                        rebuild();
                        st = min(.05, st * 1.3);
                    } else
                        st = max(.002, st * .93);
                }
            }
        }
        h = H(ker);
        return h / N;
    }
    // k ordinary colours with distance 1 and colour k with distance d6 (weight w6); the cell changes its shape
    static vector<Ke> kernelR(const double *G, int n1, int n2, double R) {
        double g[4];
        for (int i = 0; i < 4; i++)
            g[i] = G[i] / R;
        return kernel(g, n1, n2);
    }
    double annealSix(int sweeps, double lam, double d6, double w6, double T0, double T1, int EV, double maxAspect = 6) {
        int N = n1 * n2;
        vector<vector<float>> f;
        vector<Ke> ker = kernel(G, n1, n2), kd = kernelR(G, n1, n2, d6);
        c.resize(N);
        for (auto &q : kd)
            q.w *= w6;
        auto add = [&](int p, int v, float z) {
            int y = p / n1, x = p % n1;
            bool six = v == k;
            for (auto &q : six ? kd : ker) {
                int j = y + q.j, b = 0;
                while (j < 0)
                    j += n2, b--;
                while (j >= n2)
                    j -= n2, b++;
                int i = x + q.i;
                while (i < 0)
                    i += n1;
                while (i >= n1)
                    i -= n1;
                f[six ? k : md(v - s * b, k)][j * n1 + i] += z * q.w;
            }
        };
        auto rebuild = [&] {
            f.assign(k + 1, vector<float>(N, 0.f));
            for (int p = 0; p < N; p++)
                add(p, c[p], 1);
        };
        auto H = [&](const vector<Ke> &K, const vector<Ke> &Kd) {
            double t = 0;
            for (int six = 0; six < 2; six++)
                for (auto &q : six ? Kd : K) {
                    int cnt = 0, j0 = md(q.j, n2), b0 = (q.j - j0) / n2, i0 = md(q.i, n1);
                    for (int y = 0; y < n2; y++) {
                        int j = y + j0, b = b0;
                        if (j >= n2)
                            j -= n2, b++;
                        int sh = md(s * b, k);
                        const int *A = &c[y * n1], *B = &c[j * n1];
                        for (int x = 0; x < n1; x++) {
                            int i = x + i0;
                            if (i >= n1)
                                i -= n1;
                            int u = A[x], v = B[i];
                            if (six)
                                cnt += u == k && v == k;
                            else if (u < k && v < k) {
                                v += sh;
                                if (v >= k)
                                    v -= k;
                                cnt += u == v;
                            }
                        }
                    }
                    t += q.w * cnt;
                }
            return t / 2;
        };
        for (int p = 0; p < N; p++)
            c[p] = rg() % (k + 1);
        rebuild();
        double st = .03;
        static const int dx[] = {1, -1, 0, 0, 1, 1, -1, -1}, dy[] = {0, 0, 1, -1, 1, -1, 1, -1};
        for (int sw = 0; sw < sweeps; sw++) {
            double T = T0 * pow(T1 / T0, (double)sw / sweeps);
            for (int q = 0; q < N; q++) {
                int p = rg() % N, v = c[p], y = p / n1, x = p % n1, d;
                if (rg() % 4) {
                    int z = rg() % 4;
                    d = at(x + dx[z], y + dy[z]);
                } else
                    d = rg() % (k + 1);
                if (d == v)
                    continue;
                double de = f[d][p] - f[v][p];
                for (int z = 0; z < 8; z++) {
                    int r = at(x + dx[z], y + dy[z]);
                    de += lam * ((r == v) - (r == d));
                }
                if (de <= 0 || U01() < exp(-de / T))
                    add(p, v, -1), add(p, d, 1), c[p] = d;
            }
            if (EV && sw % EV == EV - 1 && sw > sweeps / 20) {
                double g[4], e[4];
                for (double &z : e)
                    z = st * (RU(-1, 1));
                g[0] = G[0] * (1 + e[0]) + G[1] * e[1];
                g[1] = G[0] * e[2] + G[1] * (1 + e[3]);
                g[2] = G[2] * (1 + e[0]) + G[3] * e[1];
                g[3] = G[2] * e[2] + G[3] * (1 + e[3]);
                double l1 = hypot(g[0], g[1]), l2 = hypot(g[2], g[3]), D = g[0] * g[3] - g[1] * g[2];
                if (D > .3 && l1 * l2 < 2.5 * D && l1 < maxAspect * l2 && l2 < maxAspect * l1) {
                    auto K = kernel(g, n1, n2), Kd = kernelR(g, n1, n2, d6);
                    for (auto &q : Kd)
                        q.w *= w6;
                    double h0 = H(ker, kd), h1 = H(K, Kd);
                    if (h1 <= h0 || U01() < exp(-(h1 - h0) / T)) {
                        for (int i = 0; i < 4; i++)
                            G[i] = g[i];
                        ker = K;
                        kd = Kd;
                        rebuild();
                        st = min(.05, st * 1.3);
                    } else
                        st = max(.002, st * .93);
                }
            }
        }
        return H(ker, kd) / N;
    }
    bool fill() { // blanks take the most common colour around them
        static const int dx[] = {1, -1, 0, 0}, dy[] = {0, 0, 1, -1};
        for (int r = 0; r < 60; r++) {
            vector<int> o = c;
            bool any = false;
            Pix q = *this;
            for (int p = 0; p < n1 * n2; p++)
                if (c[p] == k) {
                    any = true;
                    int n[16] = {0}, b = -1;
                    for (int z = 0; z < 4; z++) {
                        int v = q.at(p % n1 + dx[z], p / n1 + dy[z]);
                        if (v < k)
                            n[v]++;
                    }
                    for (int v = 0; v < k; v++)
                        if (n[v] && (b < 0 || n[v] > n[b] || (n[v] == n[b] && rg() % 2)))
                            b = v;
                    if (b >= 0)
                        o[p] = b;
                }
            c = o;
            if (!any)
                return true;
        }
        return false;
    }
    bool clean(double small) { // small pieces and four-fold corners are removed
        int N = n1 * n2;
        static const int dx[] = {1, -1, 0, 0}, dy[] = {0, 0, 1, -1};
        for (int rep = 0; rep < 400; rep++) {
            vector<char> seen(N, 0);
            bool ch = false;
            vector<int> best;
            map<int, int> bn;
            size_t bs = 1 << 30;
            for (int p = 0; p < N; p++)
                if (!seen[p]) {
                    vector<array<int, 2>> st{{p % n1, p / n1}};
                    seen[p] = 1;
                    int v = c[p];
                    map<int, int> nb;
                    vector<array<int, 3>> mem;
                    for (size_t i = 0; i < st.size(); i++) {
                        int x = st[i][0], y = st[i][1];
                        for (int z = 0; z < 4; z++) {
                            int a = x + dx[z], b = y + dy[z], w = at(a, b), id = md(b, n2) * n1 + md(a, n1);
                            if (w == v) {
                                if (!seen[id])
                                    seen[id] = 1, st.push_back({a, b});
                            } else
                                nb[w]++;
                        }
                    }
                    if (st.size() < (v == k ? small * .16 : small) && st.size() < bs) {
                        bs = st.size();
                        best.clear();
                        for (auto &q : st)
                            best.push_back(q[0]), best.push_back(q[1]);
                        bn = nb;
                    }
                }
            if (bs < (1u << 30) && bn.size()) {
                int b = -1, m = -1;
                for (auto &q : bn)
                    if (q.second > m)
                        m = q.second, b = q.first;
                for (size_t i = 0; i < best.size(); i += 2)
                    set(best[i], best[i + 1], b);
                continue;
            }
            for (int p = 0; p < N && !ch; p++) {
                int x = p % n1, y = p / n1, a = at(x - 1, y - 1), b = at(x, y - 1), d = at(x, y), e = at(x - 1, y);
                if (a != b && b != d && d != e && e != a) {
                    set(x - 1, y - 1, b);
                    ch = true;
                }
            }
            if (!ch)
                return true;
        }
        return false;
    }
    bool toFoam(Foam &F) const {
        F = Foam();
        F.k = k;
        F.s = s;
        for (int i = 0; i < 4; i++)
            F.G[i] = G[i];
        int N = n1 * n2;
        vector<int> vid(N, -1);
        static const int ex[] = {1, 0, -1, 0}, ey[] = {0, 1, 0, -1};
        // corner (i,j) is the lower left corner of pixel (i,j); direction d leaves it; left and right pixel of the
        // segment
        auto lr = [&](int i, int j, int d, int &l, int &r) {
            if (d == 0)
                l = at(i, j), r = at(i, j - 1);
            if (d == 1)
                l = at(i - 1, j), r = at(i, j);
            if (d == 2)
                l = at(i - 1, j - 1), r = at(i - 1, j);
            if (d == 3)
                l = at(i, j - 1), r = at(i - 1, j - 1);
        };
        auto pos = [&](double i, double j) { return pt{i / n1 * G[0] + j / n2 * G[2], i / n1 * G[1] + j / n2 * G[3]}; };
        for (int p = 0; p < N; p++) {
            int i = p % n1, j = p / n1, n = 0, l, r;
            for (int d = 0; d < 4; d++) {
                lr(i, j, d, l, r);
                n += l != r;
            }
            if (n >= 4)
                return false;
            if (n == 3) {
                pt q = pos(i, j);
                vid[p] = F.newV(q.first, q.second);
            }
        }
        map<pair<int, int>, int> out; // (vertex pixel, direction) -> half-edge
        for (int p = 0; p < N; p++)
            if (vid[p] >= 0)
                for (int d0 = 0; d0 < 4; d0++) {
                    int i = p % n1, j = p / n1, l, r;
                    lr(i, j, d0, l, r);
                    if (l == r || out.count({p, d0}))
                        continue;
                    vector<pt> q;
                    int d = d0, i0 = i, j0 = j, steps = 0;
                    while (true) {
                        i += ex[d];
                        j += ey[d];
                        int id = md(j, n2) * n1 + md(i, n1);
                        if (vid[id] >= 0) {
                            int a = (i - md(i, n1)) / n1, b = (j - md(j, n2)) / n2, e = F.newE(), h = 2 * e;
                            F.org[h] = vid[p];
                            F.org[h + 1] = vid[id];
                            F.wa[h] = a;
                            F.wb[h] = b;
                            F.wa[h + 1] = -a;
                            F.wb[h + 1] = -b;
                            F.cl[h] = l == k ? -1 : l;
                            F.cl[h + 1] = r == k ? -1 : F.cs(r, -b);
                            F.P[e] = q;
                            out[{p, d0}] = h;
                            out[{id, (d + 2) % 4}] = h + 1;
                            break;
                        }
                        q.push_back(pos(i, j));
                        int nd = -1;
                        for (int z = 0; z < 4; z++)
                            if (z != (d + 2) % 4) {
                                int a, b;
                                lr(i, j, z, a, b);
                                if (a != b)
                                    nd = z;
                            }
                        if (nd < 0 || ++steps > 4 * N)
                            return false;
                        d = nd;
                    }
                    (void)i0;
                    (void)j0;
                }
        for (auto &q : out) {
            int h = q.second, id = -1, d = -1;
            for (auto &w : out)
                if (w.second == (h ^ 1))
                    id = w.first.first, d = w.first.second;
            for (int z = 1; z < 4; z++) {
                auto it = out.find({id, md(d - z, 4)});
                if (it != out.end()) {
                    F.nxt[h] = it->second;
                    break;
                }
            }
        }
        return F.check();
    }
};
static double SD = .08;
static bool collapse(Foam &F, int h) { // a three-sided gap shrinks to a point
    if (F.cl[h] >= 0 || F.sides(h) != 3)
        return false;
    int n1 = h, n2 = F.nxt[n1], n3 = F.nxt[n2], a = F.org[n1], b = F.org[n2], c = F.org[n3];
    if (a == b || b == c || a == c)
        return false;
    F.regauge(b, F.wa[n1], F.wb[n1]);
    F.regauge(c, F.wa[n2], F.wb[n2]);
    if (F.wa[n3] || F.wb[n3] || F.wa[n1] || F.wb[n1] || F.wa[n2] || F.wb[n2])
        return false;
    int o0 = F.nxt[n1 ^ 1], o1 = F.nxt[n2 ^ 1], o2 = F.nxt[n3 ^ 1];
    if (F.org[o0] != a || F.org[o1] != b || F.org[o2] != c || F.nxt[o1 ^ 1] != (n1 ^ 1) || F.nxt[o2 ^ 1] != (n2 ^ 1) ||
        F.nxt[o0 ^ 1] != (n3 ^ 1))
        return false;
    F.x[a] = (F.x[a] + F.x[b] + F.x[c]) / 3;
    F.y[a] = (F.y[a] + F.y[b] + F.y[c]) / 3;
    F.nxt[o1 ^ 1] = o0;
    F.nxt[o2 ^ 1] = o1;
    F.nxt[o0 ^ 1] = o2;
    F.org[o0] = F.org[o1] = F.org[o2] = a;
    F.vt[b] = F.vt[c] = 1;
    F.dead[n1 / 2] = F.dead[n2 / 2] = F.dead[n3 / 2] = 1;
    return true;
}
static bool lens(Foam &F, int e, double at, double w,
                 double s = .01) { // a two-sided gap opens in the middle of a border: from arc length at-w to at+w
    int h = 2 * e;
    if (F.dead[e] || F.cl[h] < 0 || F.cl[h + 1] < 0)
        return false;
    auto L = F.line(h);
    vector<double> a(L.size(), 0.);
    for (size_t i = 1; i < L.size(); i++)
        a[i] = a[i - 1] + hypot(L[i].first - L[i - 1].first, L[i].second - L[i - 1].second);
    double l = a.back();
    if (at - w < .02 || at + w > l - .02)
        return false;
    auto pos = [&](double t) {
        size_t i = upper_bound(a.begin(), a.end(), t) - a.begin();
        i = min(max<size_t>(i, 1), L.size() - 1);
        double f = (t - a[i - 1]) / max(1e-12, a[i] - a[i - 1]);
        return pt{L[i - 1].first + f * (L[i].first - L[i - 1].first),
                  L[i - 1].second + f * (L[i].second - L[i - 1].second)};
    };
    pt p = pos(at - w), q = pos(at + w);
    vector<pt> A, B, l1, l2;
    for (size_t i = 1; i + 1 < L.size(); i++) {
        if (a[i] < at - w - 1e-9)
            A.push_back(L[i]);
        if (a[i] > at + w + 1e-9)
            B.push_back(L[i]);
    }
    double nx = -(q.second - p.second), ny = q.first - p.first, nl = hypot(nx, ny) + 1e-12;
    nx /= nl;
    ny /= nl;
    for (double t : {-.5, 0., .5}) {
        pt z = pos(at + t * w);
        double b = s * (1 - t * t);
        l1.push_back({z.first + b * nx, z.second + b * ny});
        l2.push_back({z.first - b * nx, z.second - b * ny});
    }
    int cL = F.cl[h], cR0 = F.cl[h + 1], WA = F.wa[h], WB = F.wb[h], cR = F.cs(cR0, WB), v = F.org[h + 1],
        N1 = F.nxt[h], PR = F.prv(h + 1);
    int vp = F.newV(p.first, p.second), vq = F.newV(q.first, q.second), f = 2 * F.newE(), g = 2 * F.newE(),
        k = 2 * F.newE();
    F.org[h + 1] = vp;
    F.wa[h] = F.wb[h] = F.wa[h + 1] = F.wb[h + 1] = 0;
    F.cl[h + 1] = cR;
    F.P[e] = A;
    F.org[f] = vp;
    F.org[f + 1] = vq;
    F.cl[f] = cL;
    F.cl[f + 1] = -1;
    F.P[f / 2] = l1;
    F.org[g] = vp;
    F.org[g + 1] = vq;
    F.cl[g] = -1;
    F.cl[g + 1] = cR;
    F.P[g / 2] = l2;
    F.org[k] = vq;
    F.org[k + 1] = v;
    F.wa[k] = WA;
    F.wb[k] = WB;
    F.wa[k + 1] = -WA;
    F.wb[k + 1] = -WB;
    F.cl[k] = cL;
    F.cl[k + 1] = cR0;
    F.P[k / 2] = B;
    F.nxt[h] = f;
    F.nxt[f] = k;
    F.nxt[k] = N1;
    F.nxt[PR] = k + 1;
    F.nxt[k + 1] = g + 1;
    F.nxt[g + 1] = h + 1;
    F.nxt[f + 1] = g;
    F.nxt[g] = f + 1;
    return true;
}
static bool unlens(Foam &F, int h) { // the reverse
    int g = F.nxt[h];
    if (F.cl[h] >= 0 || F.nxt[g] != h || g == h || g == (h ^ 1))
        return false;
    int t = g ^ 1, a = F.org[h], b = F.org[g];
    if (a == b)
        return false;
    int p = F.prv(t);
    F.cl[h] = F.cl[t];
    F.nxt[p] = h;
    F.nxt[h] = F.nxt[t];
    F.dead[g / 2] = 1;
    return dissolve(F, a) && dissolve(F, b);
}
static bool change(Foam &F, int e) {
    int h = 2 * e;
    bool g1 = F.cl[F.prv(h) ^ 1] < 0, g2 = F.cl[F.prv(h + 1) ^ 1] < 0;
    return g1 && g2 ? merge(F, e) : flip(F, e);
}
struct Mv {
    double key;
    int t, a, i, b, j;
};
static vector<Mv> moves(const Foam &F, double eps) {
    vector<Mv> M;
    for (int e = 0; e < F.ne(); e++)
        if (!F.dead[e]) {
            double l = F.len(e);
            if (l < eps)
                M.push_back({l, 0, e, 0, 0, 0});
        }
    vector<char> seen(F.nh(), 0);
    for (int h0 = 0; h0 < F.nh(); h0++)
        if (F.ok(h0) && F.cl[h0] < 0 && !seen[h0]) {
            vector<int> H;
            vector<vector<pt>> L;
            int h = h0, a = 0, b = 0;
            double per = 0;
            do {
                seen[h] = 1;
                auto q = F.line(h);
                per += F.len(h / 2);
                for (auto &p : q)
                    p.first += F.sx(a, b), p.second += F.sy(a, b);
                H.push_back(h);
                L.push_back(q);
                a += F.wa[h];
                b += F.wb[h];
                h = F.nxt[h];
            } while (h != h0);
            int n = H.size();
            if (n == 3 && per < 4 * eps)
                M.push_back({per / 4, 4, h0, 0, 0, 0});
            if (n < 4)
                continue;
            for (int i = 0; i < n; i++)
                for (int j = i + 2; j < n; j++) {
                    if (!i && j == n - 1)
                        continue;
                    double bd = 9;
                    int bi = 0, bj = 0;
                    for (size_t p = 1; p + 1 < L[i].size(); p++)
                        for (size_t q = 1; q + 1 < L[j].size(); q++) {
                            double d = hypot(L[i][p].first - L[j][q].first, L[i][p].second - L[j][q].second);
                            if (d < bd)
                                bd = d, bi = p, bj = q;
                        }
                    if (bd < eps)
                        M.push_back({bd, 2, H[i], bi, H[j], bj});
                }
        }
    for (size_t v = 0; v < F.vt.size(); v++)
        if (!F.vt[v]) {
            Foam T = F;
            if (insertGap(T, v))
                M.push_back({eps * .8, 3, (int)v, 0, 0, 0});
        }
    for (int e = 0; e < F.ne(); e++)
        if (!F.dead[e] && F.cl[2 * e] >= 0 && F.cl[2 * e + 1] >= 0 && F.len(e) > .16)
            M.push_back({eps * .85, 5, e, 0, 0, 0});
    for (int h = 0; h < F.nh(); h++)
        if (F.ok(h) && F.cl[h] < 0 && F.nxt[F.nxt[h]] == h && h < F.nxt[h] && F.len(h / 2) < 1.5 * eps)
            M.push_back({F.len(h / 2) / 2, 6, h, 0, 0, 0});
    return M;
}
static bool applyMv(Foam &F, const Mv &q) {
    return (q.t == 0   ? change(F, q.a)
            : q.t == 2 ? pinch(F, q.a, q.i, q.b, q.j)
            : q.t == 3 ? insertGap(F, q.a)
            : q.t == 5 ? lens(F, q.a, F.len(q.a) * (rg() % 2 ? .5 : RU(.2, .8)), RU(.02, .06))
            : q.t == 6 ? unlens(F, q.a)
                       : collapse(F, q.a)) &&
           F.check();
}
static double relaxE(Foam &F, double E, int tries, double eps = .06) { // downhill in the violation
    auto te = TE;
    auto tr = TR;
    for (int round = 0; round < 60 && E > 1e-13; round++) {
        auto M = moves(F, eps);
        for (auto &q : M)
            q.key += RU(0, .25 * eps);
        sort(M.begin(), M.end(), [](const Mv &a, const Mv &b) { return a.key < b.key; });
        bool any = false;
        int n = 0;
        for (auto &q : M) {
            if (n >= tries)
                break;
            Foam T = F;
            if (!applyMv(T, q))
                continue;
            n++;
            double z = solveE(T, SD, E);
            if (z < E * .98 && crossing(T) < 1e-3) {
                F = T;
                E = z;
                te = TE;
                tr = TR;
                any = true;
                break;
            }
        }
        if (!any)
            break;
    }
    TE = te;
    TR = tr;
    return E;
}
static bool kick(Foam &F, const vector<double> &te, const vector<int> &tr) {
    bool any = false;
    int n = 1 + rg() % 3;
    while (n--) {
        int h = -1;
        if (te.size() && !any) {
            double s = 0;
            for (double z : te)
                s += sqrt(z) + 1e-3;
            double q = U01() * s;
            size_t f = 0;
            for (; f + 1 < te.size(); f++) {
                q -= sqrt(te[f]) + 1e-3;
                if (q <= 0)
                    break;
            }
            h = tr[f];
        } else {
            vector<int> c, rp;
            F.faces(&c, &rp);
            h = rp[rg() % rp.size()];
        }
        if (h < 0 || h >= F.nh() || !F.ok(h))
            continue;
        auto ring = [&](int h0) {
            vector<int> r;
            int g = h0;
            do {
                r.push_back(g);
                g = F.nxt[g];
            } while (g != h0 && r.size() < 200);
            return r;
        };
        auto hs = ring(h);
        if (rg() % 3 == 0)
            h = hs[rg() % hs.size()] ^ 1, hs = ring(h);
        Foam T = F;
        bool ok = false;
        int z = rg() % 17;
        if (z < 5) {
            sort(hs.begin(), hs.end(), [&](int a, int b) { return F.len(a / 2) < F.len(b / 2); });
            int i = min<int>(hs.size() - 1, (int)(-log(U01() + 1e-12) * 1.5));
            ok = change(T, hs[i] / 2);
        } else if (z < 7) {
            int c0 = T.cl[h];
            if (c0 >= 0) {
                vector<int> cand;
                int b = 0;
                vector<int> bad(T.k, 0);
                int g = h;
                do {
                    int o = T.cl[g ^ 1];
                    if (o >= 0)
                        bad[md(o + T.s * (T.wb[g] + b), T.k)] = 1;
                    b += T.wb[g];
                    g = T.nxt[g];
                } while (g != h);
                for (int c = 0; c < T.k; c++)
                    if (!bad[c] && c != c0)
                        cand.push_back(c);
                if (cand.size()) {
                    int d = cand[rg() % cand.size()] - c0;
                    g = h;
                    do {
                        T.cl[g] = md(T.cl[g] + d, T.k);
                        g = T.nxt[g];
                    } while (g != h);
                    ok = true;
                }
            }
        } else if (z < 9)
            ok = insertGap(T, T.org[hs[rg() % hs.size()]], RU(.02, .15));
        else if (z < 11) {
            if (T.cl[h] < 0) {
                for (int r = 0; r < 6 && T.sides(h) > 3; r++) {
                    int g = h;
                    for (int i = rg() % T.sides(h); i > 0; i--)
                        g = T.nxt[g];
                    Foam Q = T;
                    if (change(Q, g / 2) && Q.check() && Q.ok(h))
                        T = Q;
                }
                ok = collapse(T, h);
            }
        } else if (z < 12) {
            double s = pow(10, RU(-2.5, -1.2));
            normal_distribution<double> N(0, s);
            for (size_t i = 0; i < T.x.size(); i++)
                T.x[i] += N(rg), T.y[i] += N(rg);
            ok = true;
        } else if (z < 13) {
            double e[4];
            for (double &q : e)
                q = RU(-.05, .05);
            auto M = [&](double &x, double &y) {
                double a = x * (1 + e[0]) + y * e[1], b = x * e[2] + y * (1 + e[3]);
                x = a;
                y = b;
            };
            M(T.G[0], T.G[1]);
            M(T.G[2], T.G[3]);
            for (size_t i = 0; i < T.x.size(); i++)
                M(T.x[i], T.y[i]);
            for (auto &P : T.P)
                for (auto &p : P)
                    M(p.first, p.second);
            ok = true;
        } else if (z < 15) {
            int e = hs[rg() % hs.size()] / 2;
            ok = lens(T, e, T.len(e) * RU(.15, .85), RU(.02, .08), RU(.003, .02));
        } else if (z < 16) {
            if (T.cl[h] < 0)
                ok = unlens(T, h);
        } else {
            auto M = moves(T, .15);
            if (M.size())
                ok = applyMv(T, M[rg() % M.size()]);
        }
        if (ok && T.check())
            F = T, any = true;
    }
    return any;
}
