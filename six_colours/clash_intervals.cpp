// clash_intervals file.six [eps] [threads] : checks a six-colouring of the plane given by polygons with whole-number
// corners and bounds, with full rounding control,
//   blank = share of the plane without colour (exact fraction), clash = chance that a random unit segment has both ends
//   in the same colour (upper bound).
// Exact part (whole numbers, 128 bit): every directed side of a tile is matched by the opposite directed side of
// exactly one tile copy; all tiles are simple and counter-clockwise; areas add up to the cell.
//   => every point outside the borders lies in exactly one tile copy.
// Clash part: for tiles T,T' with side vectors E,F:  mu(T,T') = measure{(x,angle): x in T, x+e(angle) in T'}
//     T' = T, or T' close to T:   mu = - sum (E.F) * integral over [0,1]^2 of max(0, ln|x(s)-y(t)|)
//     T' far from T:              mu = - sum (E.F) * integral over [0,1]^2 of max(0,-ln|x(s)-y(t)|)        (ln|x-y| is
//     harmonic there, so its border integral vanishes)
//   Every integral is enclosed by cutting the unit square into boxes; all numbers are intervals widened after each
//   operation.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <tuple>
#include <vector>
using namespace std;
typedef __int128 Z;
typedef long long ll;
struct P2 {
    ll x, y;
};
struct I {
    double l, h;
};
static const double WD = 0x1p-51, TN = 1e-290;
static inline I wid(double l, double h) { return {l - fabs(l) * WD - TN, h + fabs(h) * WD + TN}; }
static inline I operator+(I a, I b) { return wid(a.l + b.l, a.h + b.h); }
static inline I operator-(I a, I b) { return wid(a.l - b.h, a.h - b.l); }
static inline I operator*(I a, I b) {
    double p = a.l * b.l, q = a.l * b.h, r = a.h * b.l, s = a.h * b.h;
    return wid(min(min(p, q), min(r, s)), max(max(p, q), max(r, s)));
}
static inline I pos(double a) { return {a, a}; }
static inline I inv(I a) {
    if (!(a.l > 0)) {
        fprintf(stderr, "division by zero\n");
        exit(3);
    }
    return wid(1 / a.h, 1 / a.l);
}
static inline I sq(I a) {
    double m = max(fabs(a.l), fabs(a.h)), n = a.l > 0 ? a.l : a.h < 0 ? -a.h : 0;
    I r = wid(n * n, m * m);
    if (r.l < 0)
        r.l = 0;
    return r;
}
static inline double mag(I a) { return max(fabs(a.l), fabs(a.h)); }
// half logarithm of q, 1/4 < q < 9:  ln(q)/2 = w + w^3/3 + w^5/5 + ...,  w = (q-1)/(q+1)
static I hln1(double q) {
    if (!(q > .25 && q < 9)) {
        fprintf(stderr, "log out of range %g\n", q);
        exit(3);
    }
    I w = (pos(q) - pos(1)) * inv(pos(q) + pos(1)), w2 = sq(w), p = w, s = w;
    double m = mag(w), m2 = m * m * (1 + 1e-12);
    double rem = m;
    for (int k = 3; k < 200; k += 2) {
        p = p * w2;
        s = s + p * inv(pos(k));
        rem = mag(p);
        if (rem < 1e-19)
            break;
    }
    double t = rem * m2 / (1 - m2) * (1 + 1e-9) + 1e-300;
    return wid(s.l - t, s.h + t);
}
static inline I hln(I q) { return {hln1(q.l).l, hln1(q.h).h}; }
struct Tile {
    int c;
    vector<P2> p;
    double x0, x1, y0, y1;
};
static double UN; // size of one unit
struct Pair {
    double ax, ay, ex, ey, fx, fy;
}; // z(s,t) = a + s e - t f ; all exact doubles
struct Job {
    double cx, cy;
};
static double EPSB = 1e-15;
static atomic<ll> BOX(0);
struct Acc {
    I s{0, 0};
    ll n = 0;
};
// adds weight * integral of max(0, sg*ln|z|) over the box (centre sc,tc, half sizes hs,ht)
static void box(const Pair &p, int sg, I W, double sc, double tc, double hs, double ht, int dep, double LE, double LF,
                Acc &A) {
    A.n++;
    I cx = pos(p.ax) + pos(sc) * pos(p.ex) - pos(tc) * pos(p.fx),
      cy = pos(p.ay) + pos(sc) * pos(p.ey) - pos(tc) * pos(p.fy), q = sq(cx) + sq(cy);
    I ce = cx * pos(p.ex) + cy * pos(p.ey), cf = cx * pos(p.fx) + cy * pos(p.fy);
    double gr = (hs * mag(ce) + ht * mag(cf)) * 2 * (1 + 1e-14), v = (hs * LE + ht * LF) * (1 + 1e-14);
    I Q = wid(q.l - gr, q.h + gr + v * v * (1 + 1e-14));
    Q = wid(Q.l, Q.h);
    I ar = pos(4 * hs) * pos(ht);
    if (sg < 0 ? Q.l >= 1 : Q.h <= 1)
        return;
    bool in = sg < 0 ? Q.h < 1 : Q.l > 1;
    double wm = mag(W);
    I r;
    if (in) {
        double z = v * v / Q.l * (1 + 1e-14), er = z * z / 4 * (1 + 1e-14); // 4th-order remainder |v|^4/(4|z|^4)
        if (wm * ar.h * er * 2 > EPSB && dep < 60)
            goto cut;
        {
            I iq = inv(sq(q)), e2 = sq(pos(p.ex)) + sq(pos(p.ey)), f2 = sq(pos(p.fx)) + sq(pos(p.fy)),
              HE = (e2 * q - pos(2) * sq(ce)) * iq, HF = (f2 * q - pos(2) * sq(cf)) * iq, six = inv(pos(6));
            I val = hln(q) + six * (sq(pos(hs)) * HE + sq(pos(ht)) * HF);
            val = wid(val.l - er, val.h + er);
            if (sg < 0)
                val = {-val.h, -val.l};
            if (val.l < 0)
                val.l = 0;
            r = ar * val;
        }
    } else {
        I g = sg < 0 ? hln({Q.l, Q.l}) : hln({Q.h, Q.h});
        double top = max(0., sg < 0 ? -g.l : g.h);
        if (wm * ar.h * top > EPSB && dep < 60)
            goto cut;
        r = {0, (ar * pos(top)).h};
    }
    {
        I a = W * r;
        A.s = A.s + a;
    }
    return;
cut:
    if (hs * LE >= ht * LF) {
        hs *= .5;
        box(p, sg, W, sc - hs, tc, hs, ht, dep + 1, LE, LF, A);
        box(p, sg, W, sc + hs, tc, hs, ht, dep + 1, LE, LF, A);
    } else {
        ht *= .5;
        box(p, sg, W, sc, tc - ht, hs, ht, dep + 1, LE, LF, A);
        box(p, sg, W, sc, tc + ht, hs, ht, dep + 1, LE, LF, A);
    }
}
static int sgn(Z a) { return a > 0 ? 1 : a < 0 ? -1 : 0; }
static int ori(P2 a, P2 b, P2 c) { return sgn((Z)(b.x - a.x) * (c.y - a.y) - (Z)(b.y - a.y) * (c.x - a.x)); }
static bool onseg(P2 a, P2 b, P2 c) {
    return min(a.x, b.x) <= c.x && c.x <= max(a.x, b.x) && min(a.y, b.y) <= c.y && c.y <= max(a.y, b.y);
}
static bool meet(P2 a, P2 b, P2 c, P2 d) {
    int p = ori(a, b, c), q = ori(a, b, d), r = ori(c, d, a), s = ori(c, d, b);
    if (p != q && r != s)
        return true;
    return (p == 0 && onseg(a, b, c)) || (q == 0 && onseg(a, b, d)) || (r == 0 && onseg(c, d, a)) ||
           (s == 0 && onseg(c, d, b));
}
static string str(Z a) {
    if (a < 0)
        return "-" + str(-a);
    string s;
    do {
        s += char('0' + (int)(a % 10));
        a /= 10;
    } while (a > 0);
    reverse(s.begin(), s.end());
    return s;
}
static Z fdiv(Z a, Z b) {
    Z q = a / b;
    if (a % b != 0 && (a < 0) != (b < 0))
        q--;
    return q;
}
static void bad(const char *s) {
    printf("REJECTED: %s\n", s);
    exit(1);
}
int main(int ac, char **av) {
    FILE *f = fopen(av[1], "r");
    if (!f)
        return 2;
    char w[16];
    ll D, n;
    P2 U, V;
    int pm[6];
    if (fscanf(f, "%15s D %lld U %lld %lld W %lld %lld PERM %d %d %d %d %d %d N %lld", w, &D, &U.x, &U.y, &V.x, &V.y,
               pm, pm + 1, pm + 2, pm + 3, pm + 4, pm + 5, &n) != 13 ||
        string(w) != "SIX1")
        bad("header");
    if (ac > 2)
        EPSB = atof(av[2]);
    int TH = ac > 3 ? atoi(av[3]) : 8;
    if (D <= 0 || (D & (D - 1)) || D > (1ll << 40))
        bad("unit must be a power of two");
    int see[6] = {0};
    for (int i = 0; i < 6; i++) {
        if (pm[i] < 0 || pm[i] > 5 || see[pm[i]]++)
            bad("colour rule");
    }
    Z det = (Z)U.x * V.y - (Z)U.y * V.x;
    if (det <= 0)
        bad("cell");
    vector<Tile> T(n);
    for (auto &t : T) {
        int m;
        if (fscanf(f, "%d %d", &t.c, &m) != 2 || m < 3 || t.c < -1 || t.c > 5)
            bad("tile");
        t.p.resize(m);
        for (auto &q : t.p) {
            if (fscanf(f, "%lld %lld", &q.x, &q.y) != 2 || llabs(q.x) > 64 * D || llabs(q.y) > 64 * D)
                bad("corner");
        }
    }
    if (fscanf(f, "%15s", w) == 1)
        bad("extra text");
    fclose(f);
    // exact part
    typedef tuple<ll, ll, ll, ll> K;
    map<K, int> sides;
    Z sum = 0, bl = 0;
    size_t tot = 0;
    for (auto &t : T) {
        Z a = 0;
        int m = t.p.size();
        tot += m;
        for (int i = 0; i < m; i++) {
            P2 p = t.p[i], q = t.p[(i + 1) % m];
            if (p.x == q.x && p.y == q.y)
                bad("empty side");
            a += (Z)p.x * q.y - (Z)p.y * q.x;
            for (int dir = 0; dir < 2; dir++) {
                P2 s = dir ? q : p, e = dir ? p : q;
                Z al = fdiv((Z)s.x * V.y - (Z)s.y * V.x, det), be = fdiv((Z)U.x * s.y - (Z)U.y * s.x, det);
                ll rx = (ll)(s.x - al * U.x - be * V.x), ry = (ll)(s.y - al * U.y - be * V.y);
                K k(rx, ry, e.x - s.x, e.y - s.y);
                sides[k] += dir ? -1 : 1;
            }
        }
        if (a <= 0)
            bad("tile not counter-clockwise");
        sum += a;
        if (t.c < 0)
            bl += a;
        for (int i = 0; i < m; i++)
            for (int j = i + 1; j < m; j++) {
                P2 a1 = t.p[i], b1 = t.p[(i + 1) % m], c1 = t.p[j], d1 = t.p[(j + 1) % m];
                if (j == i + 1 || (i == 0 && j == m - 1)) {
                    P2 o = j == i + 1 ? a1 : c1, mid = j == i + 1 ? b1 : a1, z = j == i + 1 ? d1 : b1;
                    if (ori(o, mid, z) == 0 && (Z)(o.x - mid.x) * (z.x - mid.x) + (Z)(o.y - mid.y) * (z.y - mid.y) > 0)
                        bad("tile turns back on itself");
                    continue;
                }
                if (meet(a1, b1, c1, d1))
                    bad("tile crosses itself");
            }
    }
    for (auto &s : sides)
        if (s.second)
            bad("a side has no partner");
    if (sum != 2 * det)
        bad("areas do not add up to the cell");
    printf("exact part: %lld tiles, %zu corners, every side matched, all tiles simple, areas add up\n", n, tot);
    printf("blank = %s / %s = %.9e\n", str(bl).c_str(), str(2 * det).c_str(), (double)bl / (double)(2 * det));
    // clash part
    UN = 1. / D;
    for (auto &t : T) {
        t.x0 = t.y0 = 1e18;
        t.x1 = t.y1 = -1e18;
        for (auto &q : t.p)
            t.x0 = min(t.x0, q.x * UN), t.x1 = max(t.x1, q.x * UN), t.y0 = min(t.y0, q.y * UN),
            t.y1 = max(t.y1, q.y * UN);
    }
    double A = (double)det * UN * UN, nu = hypot(U.x * UN, U.y * UN), nv = hypot(V.x * UN, V.y * UN);
    struct TP {
        int i, j;
        ll a, b;
        int sg;
    };
    vector<TP> tp;
    int skipped = 0;
    for (int i = 0; i < n; i++)
        if (T[i].c >= 0)
            for (int j = 0; j < n; j++)
                if (T[j].c >= 0) {
                    double cx = (T[i].x0 + T[i].x1 - T[j].x0 - T[j].x1) / 2,
                           cy = (T[i].y0 + T[i].y1 - T[j].y0 - T[j].y1) / 2,
                           R = 1.001 + hypot(T[i].x1 - T[i].x0, T[i].y1 - T[i].y0) / 2 +
                               hypot(T[j].x1 - T[j].x0, T[j].y1 - T[j].y0) / 2,
                           a0 = (cx * V.y - cy * V.x) * UN / A, b0 = (U.x * cy - U.y * cx) * UN / A,
                           ra = R * nv / A + 1, rb = R * nu / A + 1;
                    for (ll b = (ll)floor(b0 - rb); b <= b0 + rb; b++) {
                        int c = T[j].c;
                        for (ll z = ((b % 720) + 720) % 720; z > 0; z--)
                            c = pm[c];
                        if (c != T[i].c)
                            continue;
                        for (ll a = (ll)floor(a0 - ra); a <= a0 + ra; a++) {
                            double ox = (a * U.x + b * V.x) * UN, oy = (a * U.y + b * V.y) * UN,
                                   gx = max(max(T[j].x0 + ox - T[i].x1, T[i].x0 - T[j].x1 - ox), 0.),
                                   gy = max(max(T[j].y0 + oy - T[i].y1, T[i].y0 - T[j].y1 - oy), 0.);
                            if (gx * gx + gy * gy > 1.0001)
                                continue;
                            bool same = i == j && !a && !b;
                            int sg = 1;
                            if (!same) { // smallest corner distance decides the form (both are valid for different
                                         // tiles)
                                double md = 9;
                                for (auto &p : T[i].p)
                                    for (auto &q : T[j].p) {
                                        double dx = (p.x - q.x) * UN - ox, dy = (p.y - q.y) * UN - oy;
                                        md = min(md, dx * dx + dy * dy);
                                    }
                                if (md > .49 * 1.3)
                                    sg = -1;
                            }
                            tp.push_back({i, j, a, b, sg});
                        }
                    }
                }
    (void)skipped;
    auto t0 = chrono::steady_clock::now();
    atomic<size_t> next(0);
    I total{0, 0};
    mutex mu;
    vector<I> per(tp.size());
    vector<thread> th;
    for (int k = 0; k < TH; k++)
        th.emplace_back([&] {
            Acc L;
            for (size_t z; (z = next++) < tp.size();) {
                const TP &q = tp[z];
                Acc B;
                const auto &a = T[q.i].p, &b = T[q.j].p;
                int m = a.size(), l = b.size();
                ll ox = q.a * U.x + q.b * V.x, oy = q.a * U.y + q.b * V.y;
                for (int i = 0; i < m; i++) {
                    P2 a0 = a[i], a1 = a[(i + 1) % m];
                    double ex = (a1.x - a0.x) * UN, ey = (a1.y - a0.y) * UN, LE = sqrt(ex * ex + ey * ey) * (1 + 1e-14);
                    for (int j = 0; j < l; j++) {
                        P2 b0 = b[j], b1 = b[(j + 1) % l];
                        Pair p;
                        p.ex = ex;
                        p.ey = ey;
                        p.fx = (b1.x - b0.x) * UN;
                        p.fy = (b1.y - b0.y) * UN;
                        p.ax = (a0.x - b0.x - ox) * UN;
                        p.ay = (a0.y - b0.y - oy) * UN;
                        Z dt = (Z)(a1.x - a0.x) * (b1.x - b0.x) + (Z)(a1.y - a0.y) * (b1.y - b0.y);
                        if (dt == 0)
                            continue;
                        double dd = -(double)dt * UN * UN;
                        double LF = sqrt(p.fx * p.fx + p.fy * p.fy) * (1 + 1e-14);
                        box(p, q.sg, wid(dd, dd), .5, .5, .5, .5, 0, LE, LF, B);
                    }
                }
                per[z] = B.s;
                L.s = L.s + B.s;
                L.n += B.n;
            }
            lock_guard<mutex> g(mu);
            total = total + L.s;
            BOX += L.n;
        });
    for (auto &t : th)
        t.join();
    I twoPiA = pos(2) * I{3.141592653589793, 3.1415926535897936} * wid((double)det, (double)det) * pos(UN) * pos(UN);
    I cl = total * inv(twoPiA);
    if (cl.l < 0)
        cl.l = 0;
    double self = 0, nb = 0;
    for (size_t z = 0; z < tp.size(); z++)
        (tp[z].i == tp[z].j && !tp[z].a && !tp[z].b ? self : nb) += per[z].h;
    ll M = (ll)floor(1 / cl.h) + 2;
    while (M > 0 && !((pos((double)M) * cl).h < 1))
        M--;
    printf("clash between %.9e and %.9e   (own tile %.1f%%, other tiles %.1f%%; %zu tile pairs, %lld boxes, %.1fs)\n",
           cl.l, cl.h, 100 * self / (self + nb), 100 * nb / (self + nb), tp.size(), (ll)BOX,
           chrono::duration<double>(chrono::steady_clock::now() - t0).count());
    if (bl == 0)
        printf("RESULT: every unit-distance graph with at most %lld edges can be coloured with six colours\n", M);
    else
        printf("RESULT: blank %.9e, clash <= %.9e\n", (double)bl / (double)(2 * det), cl.h);
    return 0;
}
