// random_segments file.six seconds threads [seed] : plain random unit segments thrown on the colouring; no formula
// involved. Prints shares of blank points and of one-coloured segments.
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
using namespace std;
typedef long long ll;
struct Rn {
    uint64_t s[4];
    uint64_t next() {
        auto r = [](uint64_t x, int k) { return (x << k) | (x >> (64 - k)); };
        uint64_t q = r(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = r(s[3], 45);
        return q;
    }
    double u() { return (next() >> 11) * 0x1p-53; }
};
int main(int ac, char **av) {
    FILE *f = fopen(av[1], "r");
    char w[16];
    ll D, n, ux, uy, wx, wy;
    int pm[6];
    if (fscanf(f, "%15s D %lld U %lld %lld W %lld %lld PERM %d %d %d %d %d %d N %lld", w, &D, &ux, &uy, &wx, &wy, pm,
               pm + 1, pm + 2, pm + 3, pm + 4, pm + 5, &n) != 13)
        return 1;
    struct T {
        int c;
        vector<double> x, y;
    };
    vector<T> t(n);
    for (auto &q : t) {
        int m;
        if (fscanf(f, "%d %d", &q.c, &m) != 2)
            return 1;
        for (int i = 0; i < m; i++) {
            ll a, b;
            if (fscanf(f, "%lld %lld", &a, &b) != 2)
                return 1;
            q.x.push_back((double)a / D);
            q.y.push_back((double)b / D);
        }
    }
    double U = (double)ux / D, V = (double)uy / D, W = (double)wx / D, Y = (double)wy / D, det = U * Y - V * W;
    const int N1 = 2048,
              N2 = 4096; // table of small cells: tile if no border passes, else list of candidate tile copies
    struct C {
        int t, a, b;
    };
    vector<vector<C>> cand((size_t)N1 * N2);
    vector<C> flat((size_t)N1 * N2, C{-9, 0, 0});
    auto LX = [&](double x, double y) { return (x * Y - y * W) / det; };
    auto LY = [&](double x, double y) { return (U * y - V * x) / det; };
    auto add = [&](int i, int j, int k) {
        int a = 0, b = 0;
        while (i < 0)
            i += N1, a++;
        while (i >= N1)
            i -= N1, a--;
        while (j < 0)
            j += N2, b++;
        while (j >= N2)
            j -= N2, b--;
        auto &v = cand[(size_t)j * N1 + i];
        for (auto &c : v)
            if (c.t == k && c.a == a && c.b == b)
                return;
        v.push_back({k, a, b});
    }; // tile copy k + aU + bW covers part of the base cell (i,j)
    for (int k = 0; k < n; k++) {
        int m = t[k].x.size();
        double lo = 1e9, hi = -1e9;
        vector<double> p(m), q(m);
        for (int i = 0; i < m; i++)
            p[i] = LX(t[k].x[i], t[k].y[i]) * N1, q[i] = LY(t[k].x[i], t[k].y[i]) * N2, lo = min(lo, q[i]),
            hi = max(hi, q[i]);
        for (int i = 0; i < m; i++) {
            int z = (i + 1) % m;
            double l = max(fabs(p[z] - p[i]), fabs(q[z] - q[i]));
            int st = (int)ceil(l * 2) + 1;
            for (int s = 0; s <= st; s++) {
                double a = p[i] + (p[z] - p[i]) * s / st, b = q[i] + (q[z] - q[i]) * s / st;
                for (int e = -1; e <= 1; e++)
                    for (int g = -1; g <= 1; g++)
                        add((int)floor(a) + e, (int)floor(b) + g, k);
            }
        }
        for (int j = (int)floor(lo); j <= hi; j++) {
            vector<double> X;
            double h = j + .5;
            for (int i = 0; i < m; i++) {
                int z = (i + 1) % m;
                if ((q[i] > h) != (q[z] > h))
                    X.push_back(p[i] + (h - q[i]) / (q[z] - q[i]) * (p[z] - p[i]));
            }
            sort(X.begin(), X.end());
            for (size_t z = 0; z + 1 < X.size(); z += 2)
                for (int i = (int)ceil(X[z] - .5); i + .5 < X[z + 1]; i++) {
                    int i2 = i, j2 = j, a = 0, b = 0;
                    while (i2 < 0)
                        i2 += N1, a++;
                    while (i2 >= N1)
                        i2 -= N1, a--;
                    while (j2 < 0)
                        j2 += N2, b++;
                    while (j2 >= N2)
                        j2 -= N2, b--;
                    flat[(size_t)j2 * N1 + i2] = {k, a, b};
                }
        }
    }
    int pw[12][7];
    for (int c = 0; c < 6; c++)
        pw[0][c] = c;
    for (int b = 1; b < 12; b++)
        for (int c = 0; c < 6; c++)
            pw[b][c] = pm[pw[b - 1][c]];
    ll odd = 0;
    auto col = [&](double x, double y, int &bad) -> int {
        double p = LX(x, y), q = LY(x, y);
        double fa = floor(p), fb = floor(q);
        p -= fa;
        q -= fb;
        int i = min(N1 - 1, (int)(p * N1)), j = min(N2 - 1, (int)(q * N2)), B = ((int)fb % 12 + 12) % 12;
        size_t id = (size_t)j * N1 + i;
        if (cand[id].empty()) {
            auto &c = flat[id];
            int k = t[c.t].c;
            return k < 0 ? -1 : pw[((B - (-c.b)) % 12 + 12) % 12][k];
        }
        double bx = p * U + q * W, by = p * V + q * Y;
        int r = -2, hits = 0;
        for (auto &c : cand[id]) {
            double X = bx - c.a * U - c.b * W, Z = by - c.a * V - c.b * Y;
            auto &q2 = t[c.t];
            int m = q2.x.size();
            bool in = false;
            for (int a = 0, b = m - 1; a < m; b = a++)
                if ((q2.y[a] > Z) != (q2.y[b] > Z) &&
                    X < (q2.x[b] - q2.x[a]) * (Z - q2.y[a]) / (q2.y[b] - q2.y[a]) + q2.x[a])
                    in = !in;
            if (in) {
                hits++;
                r = q2.c < 0 ? -1 : pw[((B + c.b) % 12 + 12) % 12][q2.c];
            }
        }
        if (hits != 1)
            bad++;
        return r;
    };
    (void)odd;
    double secs = atof(av[2]);
    int TH = atoi(av[3]);
    ll seed = ac > 4 ? atoll(av[4]) : 1;
    vector<ll> ns(TH, 0), hit(TH, 0), bl(TH, 0), bd(TH, 0);
    vector<thread> th;
    auto t0 = chrono::steady_clock::now();
    for (int k = 0; k < TH; k++)
        th.emplace_back([&, k] {
            Rn R;
            uint64_t z = seed * 1000003 + k;
            for (auto &s : R.s) {
                z += 0x9e3779b97f4a7c15ull;
                uint64_t v = z;
                v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ull;
                v = (v ^ (v >> 27)) * 0x94d049bb133111ebull;
                s = v ^ (v >> 31);
            }
            int bad = 0;
            ll n0 = 0, h = 0, b = 0;
            while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < secs)
                for (int r = 0; r < 100000; r++) {
                    double u = R.u(), v = R.u(), x = u * U + v * W, y = u * V + v * Y, a = R.u() * 2 * M_PI;
                    int c = col(x, y, bad);
                    n0++;
                    if (c == -1) {
                        b++;
                        continue;
                    }
                    int d = col(x + cos(a), y + sin(a), bad);
                    if (c == d)
                        h++;
                }
            ns[k] = n0;
            hit[k] = h;
            bl[k] = b;
            bd[k] = bad;
        });
    for (auto &q : th)
        q.join();
    double N = 0, H = 0, B = 0, X = 0;
    for (int k = 0; k < TH; k++)
        N += ns[k], H += hit[k], B += bl[k], X += bd[k];
    printf("%.4e segments: one-coloured %.0f -> clash %.4e +- %.1e ; blank %.5e +- %.1e ; unclear points %.0f\n", N, H,
           H / N, sqrt(H) / N, B / N, sqrt(B) / N, X);
}
