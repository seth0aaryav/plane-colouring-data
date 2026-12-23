// clash_direct.c : direct computation of the clash rate of a periodic colouring (.six file)
//   p = (1/(2 pi A)) * Integral_{cell} L(x) dx ,
//   L(x) = length of the part of the unit circle around x lying in polygon copies with the colour of x.
// No border formula: L(x) is evaluated point by point from the crossings of the circle with the polygons,
// on a grid of midpoints (mode det) or at random points (mode plain). Blank polygons (colour -1) count as uncoloured.
// Build: cc -O2 -o clash_direct clash_direct.c -lm
// Use:   ./clash_direct file.six det m      ./clash_direct file.six plain N seed      ./clash_direct file.six selftest
// n
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CH 12
#define MAXC 512
#define TWO_PI 6.283185307179586476925286766559

typedef struct {
    int q, a, b, col, k;
    double *x, *y;             // k+1 entries (closed list)
    double bx0, bx1, by0, by1; // bounding box
    double cx, cy, r;          // bounding circle
    int nch;
    double *chx, *chy, *chr;
} Copy;

static int NP;
static long long Dll, Uxi, Uyi, Wxi, Wyi;
static double DD, Ux, Uy, Wx, Wy, Acell;
static int bk[64], bcol[64];
static long long *bxi[64], *byi[64];
static Copy base[64];
static Copy *tg[64];
static int ntg[64];
static int selfidx[64];
static double EL2;
static long nbad_alt = 0;

static void make_copy(Copy *C, int q, int a, int b) {
    int k = bk[q];
    C->q = q;
    C->a = a;
    C->b = b;
    C->col = bcol[q];
    C->k = k;
    C->x = malloc((k + 1) * sizeof(double));
    C->y = malloc((k + 1) * sizeof(double));
    C->bx0 = C->by0 = 1e300;
    C->bx1 = C->by1 = -1e300;
    for (int j = 0; j <= k; j++) {
        long long xi = bxi[q][j % k] + a * Uxi + b * Wxi, yi = byi[q][j % k] + a * Uyi + b * Wyi;
        C->x[j] = (double)xi / DD;
        C->y[j] = (double)yi / DD;
        if (C->x[j] < C->bx0)
            C->bx0 = C->x[j];
        if (C->x[j] > C->bx1)
            C->bx1 = C->x[j];
        if (C->y[j] < C->by0)
            C->by0 = C->y[j];
        if (C->y[j] > C->by1)
            C->by1 = C->y[j];
    }
    C->cx = 0.5 * (C->bx0 + C->bx1);
    C->cy = 0.5 * (C->by0 + C->by1);
    C->r = 0;
    for (int j = 0; j < k; j++) {
        double d = hypot(C->x[j] - C->cx, C->y[j] - C->cy);
        if (d > C->r)
            C->r = d;
    }
    C->r = C->r * (1 + 1e-12) + 1e-13;
    C->nch = (k + CH - 1) / CH;
    C->chx = malloc(C->nch * sizeof(double));
    C->chy = malloc(C->nch * sizeof(double));
    C->chr = malloc(C->nch * sizeof(double));
    for (int c = 0; c < C->nch; c++) {
        int j0 = c * CH, j1 = j0 + CH;
        if (j1 > k)
            j1 = k;
        double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for (int j = j0; j <= j1; j++) {
            if (C->x[j] < x0)
                x0 = C->x[j];
            if (C->x[j] > x1)
                x1 = C->x[j];
            if (C->y[j] < y0)
                y0 = C->y[j];
            if (C->y[j] > y1)
                y1 = C->y[j];
        }
        double mx = 0.5 * (x0 + x1), my = 0.5 * (y0 + y1), r = 0;
        for (int j = j0; j <= j1; j++) {
            double d = hypot(C->x[j] - mx, C->y[j] - my);
            if (d > r)
                r = d;
        }
        C->chx[c] = mx;
        C->chy[c] = my;
        C->chr[c] = r * (1 + 1e-12) + 1e-13;
    }
}

static void load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) {
        perror("open");
        exit(1);
    }
    char tag[64];
    long long v[8];
    if (fscanf(f, "%63s", tag) != 1 || strcmp(tag, "SIX1")) {
        fprintf(stderr, "bad header\n");
        exit(1);
    }
    fscanf(f, "%63s %lld", tag, &Dll);
    fscanf(f, "%63s %lld %lld", tag, &Uxi, &Uyi);
    fscanf(f, "%63s %lld %lld", tag, &Wxi, &Wyi);
    fscanf(f, "%63s", tag);
    for (int i = 0; i < 6; i++) {
        fscanf(f, "%lld", &v[i]);
        if (v[i] != i) {
            fprintf(stderr, "PERM not identity\n");
            exit(1);
        }
    }
    fscanf(f, "%63s %d", tag, &NP);
    DD = (double)Dll;
    Ux = Uxi / DD;
    Uy = Uyi / DD;
    Wx = Wxi / DD;
    Wy = Wyi / DD;
    Acell = fabs(Ux * Wy - Uy * Wx);
    double el2 = 0;
    for (int i = 0; i < NP; i++) {
        fscanf(f, "%d %d", &bcol[i], &bk[i]);
        bxi[i] = malloc(bk[i] * sizeof(long long));
        byi[i] = malloc(bk[i] * sizeof(long long));
        for (int j = 0; j < bk[i]; j++)
            fscanf(f, "%lld %lld", &bxi[i][j], &byi[i][j]);
    }
    fclose(f);
    if (getenv("SWAP") && atoi(getenv("SWAP"))) {
        long long t;
        t = Uxi;
        Uxi = Uyi;
        Uyi = t;
        t = Wxi;
        Wxi = Wyi;
        Wyi = t;
        Ux = Uxi / DD;
        Uy = Uyi / DD;
        Wx = Wxi / DD;
        Wy = Wyi / DD;
        for (int i = 0; i < NP; i++) {
            int k = bk[i];
            long long *nx = malloc(k * sizeof(long long)), *ny = malloc(k * sizeof(long long));
            for (int j = 0; j < k; j++) {
                nx[j] = byi[i][k - 1 - j];
                ny[j] = bxi[i][k - 1 - j];
            }
            bxi[i] = nx;
            byi[i] = ny;
        }
        printf("# SWAP: picture transposed\n");
    }
    for (int i = 0; i < NP; i++) {
        make_copy(&base[i], i, 0, 0);
        for (int j = 0; j < bk[i]; j++) {
            double ex = base[i].x[j + 1] - base[i].x[j], ey = base[i].y[j + 1] - base[i].y[j];
            double l2 = ex * ex + ey * ey;
            if (l2 > el2)
                el2 = l2;
        }
    }
    EL2 = el2 * 1.001 + 1e-12;
    // target lists: same-colour copies whose bounding box is within distance <= 1 of the base polygon's bounding box
    for (int i = 0; i < NP; i++) {
        tg[i] = malloc(64 * sizeof(Copy));
        ntg[i] = 0;
        selfidx[i] = -1;
        for (int q = 0; q < NP; q++)
            if (bcol[q] == bcol[i])
                for (int a = -4; a <= 4; a++)
                    for (int b = -3; b <= 3; b++) {
                        Copy C;
                        make_copy(&C, q, a, b);
                        double gx = fmax(0, fmax(C.bx0 - base[i].bx1, base[i].bx0 - C.bx1));
                        double gy = fmax(0, fmax(C.by0 - base[i].by1, base[i].by0 - C.by1));
                        if (gx * gx + gy * gy <= 1.0 + 1e-9) {
                            if (abs(a) == 4 || abs(b) == 3) {
                                fprintf(stderr, "window too small\n");
                                exit(1);
                            }
                            if (q == i && a == 0 && b == 0)
                                selfidx[i] = ntg[i];
                            tg[i][ntg[i]++] = C;
                        } else {
                            free(C.x);
                            free(C.y);
                            free(C.chx);
                            free(C.chy);
                            free(C.chr);
                        }
                    }
        if (selfidx[i] < 0) {
            fprintf(stderr, "no self\n");
            exit(1);
        }
    }
}

// exact-in-double length of the part of the unit circle around (px,py) inside polygon copy Q (simple, CCW)
static inline double arclen(const Copy *Q, double px, double py) {
    double dx = px - Q->cx, dy = py - Q->cy, dc = sqrt(dx * dx + dy * dy);
    if (dc > 1.0 + Q->r + 1e-12)
        return 0.0;
    if (dc + Q->r < 1.0 - 1e-12)
        return 0.0;
    double ang[MAXC];
    int typ[MAXC];
    int n = 0;
    const double *X = Q->x, *Y = Q->y;
    int k = Q->k;
    for (int c = 0; c < Q->nch; c++) {
        double ux = px - Q->chx[c], uy = py - Q->chy[c];
        double d = sqrt(ux * ux + uy * uy);
        if (fabs(d - 1.0) > Q->chr[c] + 1e-12)
            continue;
        int j0 = c * CH, j1 = j0 + CH;
        if (j1 > k)
            j1 = k;
        double fx = X[j0] - px, fy = Y[j0] - py, d2a = fx * fx + fy * fy;
        for (int j = j0; j < j1; j++) {
            double gx = X[j + 1] - px, gy = Y[j + 1] - py, d2b = gx * gx + gy * gy;
            int ia = d2a < 1.0, ib = d2b < 1.0;
            if (ia != ib) {
                double ex = gx - fx, ey = gy - fy;
                double A = ex * ex + ey * ey, B = fx * ex + fy * ey, C = d2a - 1.0;
                double disc = B * B - A * C;
                if (disc < 0)
                    disc = 0;
                double sq = sqrt(disc);
                double qq = -(B + (B >= 0 ? sq : -sq));
                double r1 = qq / A, r2 = (qq != 0.0) ? C / qq : r1;
                double s = ia ? fmax(r1, r2) : fmin(r1, r2);
                if (s < 0)
                    s = 0;
                if (s > 1)
                    s = 1;
                if (n < MAXC) {
                    ang[n] = atan2(fy + s * ey, fx + s * ex);
                    typ[n] = ia ? 1 : -1;
                    n++;
                }
            } else if (!ia && (d2a < 1.0 + EL2 || d2b < 1.0 + EL2)) {
                double ex = gx - fx, ey = gy - fy;
                double A = ex * ex + ey * ey, B = fx * ex + fy * ey, C = d2a - 1.0;
                double disc = B * B - A * C;
                if (disc > 0 && B < 0 && -B < A) {
                    double sq = sqrt(disc);
                    double qq = -(B - sq);           // B<0: -(B + sign(B) sq) = -B + sq > 0
                    double r1 = qq / A, r2 = C / qq; // r1 = larger root, r2 = smaller root
                    double sa = fmin(r1, r2), sb = fmax(r1, r2);
                    if (sa < 0)
                        sa = 0;
                    if (sb > 1)
                        sb = 1;
                    if (n + 1 < MAXC) {
                        ang[n] = atan2(fy + sa * ey, fx + sa * ex);
                        typ[n] = -1;
                        n++; // edge enters the disc: circle leaves Q
                        ang[n] = atan2(fy + sb * ey, fx + sb * ex);
                        typ[n] = 1;
                        n++; // edge leaves the disc: circle enters Q
                    }
                }
            }
            fx = gx;
            fy = gy;
            d2a = d2b;
        }
    }
    if (n == 0)
        return 0.0;
    for (int i = 1; i < n; i++) {
        double a = ang[i];
        int t = typ[i];
        int j = i - 1;
        while (j >= 0 && ang[j] > a) {
            ang[j + 1] = ang[j];
            typ[j + 1] = typ[j];
            j--;
        }
        ang[j + 1] = a;
        typ[j + 1] = t;
    }
    double tot = 0;
    int okalt = (n % 2 == 0);
    for (int i = 0; i < n; i++) {
        tot -= typ[i] * ang[i];
        if (i > 0 && typ[i] == typ[i - 1])
            okalt = 0;
    }
    if (typ[0] == -1)
        tot += TWO_PI;
    if (!okalt)
        nbad_alt++;
    return tot;
}

static inline int pip(const Copy *Q, double px, double py) {
    if (px < Q->bx0 || px > Q->bx1 || py < Q->by0 || py > Q->by1)
        return 0;
    int c = 0;
    const double *X = Q->x, *Y = Q->y;
    for (int j = 0; j < Q->k; j++) {
        double ay = Y[j], by = Y[j + 1];
        if ((ay > py) != (by > py)) {
            double xc = X[j] + (py - ay) / (by - ay) * (X[j + 1] - X[j]);
            if (xc > px)
                c ^= 1;
        }
    }
    return c;
}
static double dist_boundary(const Copy *Q, double px, double py, int *inside) {
    double best = 1e300;
    int c = 0;
    for (int j = 0; j < Q->k; j++) {
        double ax = Q->x[j], ay = Q->y[j], bx = Q->x[j + 1], by = Q->y[j + 1];
        double ex = bx - ax, ey = by - ay, fx = px - ax, fy = py - ay;
        double t = (fx * ex + fy * ey) / (ex * ex + ey * ey);
        if (t < 0)
            t = 0;
        if (t > 1)
            t = 1;
        double dx = fx - t * ex, dy = fy - t * ey, d2 = dx * dx + dy * dy;
        if (d2 < best)
            best = d2;
        if ((ay > py) != (by > py)) {
            double xc = ax + (py - ay) / (by - ay) * ex;
            if (xc > px)
                c ^= 1;
        }
    }
    *inside = c;
    return sqrt(best);
}
static double maxdist(const Copy *Q, double px, double py) {
    double best = 0;
    for (int j = 0; j < Q->k; j++) {
        double dx = Q->x[j] - px, dy = Q->y[j] - py, d2 = dx * dx + dy * dy;
        if (d2 > best)
            best = d2;
    }
    return sqrt(best);
}

// ---------- zones: quadtree leaves (size SLEAF) that can contain points x of P_i with L(x) > 0 ----------
typedef struct {
    double x0, y0;
} Leaf;
static Leaf *leaves[64];
static int nleaf[64], capleaf[64];
static double SLEAF;
static long nboxes = 0;
static int NOCULL = 0, GLOBALP = 0;
static void subdivide(int i, double x0, double y0, double s) {
    const Copy *P = &base[i];
    if (x0 > P->bx1 || x0 + s < P->bx0 || y0 > P->by1 || y0 + s < P->by0)
        return;
    nboxes++;
    double cx = x0 + 0.5 * s, cy = y0 + 0.5 * s, r = s * 0.70710678118654752440 * (1 + 1e-9) + 1e-12;
    int ins;
    double dP = dist_boundary(P, cx, cy, &ins);
    if (!ins && dP > r)
        return; // box does not meet P
    int act = NOCULL;
    for (int t = 0; t < ntg[i] && !act; t++) {
        const Copy *Q = &tg[i][t];
        double dc = hypot(cx - Q->cx, cy - Q->cy);
        if (dc - Q->r > 1 + r)
            continue; // every point of Q farther than 1 from every box point
        if (maxdist(Q, cx, cy) <= 1 - r)
            continue; // every point of Q closer than 1 to every box point
        double dq;
        if (t == selfidx[i])
            dq = ins ? 0 : dP;
        else {
            int iq;
            dq = dist_boundary(Q, cx, cy, &iq);
            if (iq)
                dq = 0;
        }
        if (dq >= 1 + r)
            continue;
        act = 1;
    }
    if (!act)
        return;
    if (s <= SLEAF * 1.000001) {
        if (nleaf[i] == capleaf[i]) {
            capleaf[i] = capleaf[i] ? 2 * capleaf[i] : 4096;
            leaves[i] = realloc(leaves[i], capleaf[i] * sizeof(Leaf));
        }
        leaves[i][nleaf[i]].x0 = x0;
        leaves[i][nleaf[i]].y0 = y0;
        nleaf[i]++;
        return;
    }
    double h = 0.5 * s;
    subdivide(i, x0, y0, h);
    subdivide(i, x0 + h, y0, h);
    subdivide(i, x0, y0 + h, h);
    subdivide(i, x0 + h, y0 + h, h);
}
static int cmpleaf(const void *a, const void *b) {
    const Leaf *p = a, *q = b;
    if (p->y0 != q->y0)
        return p->y0 < q->y0 ? -1 : 1;
    return p->x0 < q->x0 ? -1 : (p->x0 > q->x0);
}
static int cmpd(const void *a, const void *b) {
    double p = *(const double *)a, q = *(const double *)b;
    return p < q ? -1 : (p > q);
}
static long build_zones(int leaflog, int verbose) {
    SLEAF = ldexp(1.0, -leaflog);
    double S0 = 0.125;
    long tot = 0;
    for (int i = 0; i < NP; i++) {
        nleaf[i] = 0;
        if (bcol[i] < 0)
            continue;
        double xa = floor(base[i].bx0 / S0) * S0, ya = floor(base[i].by0 / S0) * S0;
        for (double y = ya; y < base[i].by1; y += S0)
            for (double x = xa; x < base[i].bx1; x += S0)
                subdivide(i, x, y, S0);
        qsort(leaves[i], nleaf[i], sizeof(Leaf), cmpleaf);
        tot += nleaf[i];
        if (verbose)
            printf("  poly %2d colour %d: %d targets, %d active leaves (area %.6f)\n", i, bcol[i], ntg[i], nleaf[i],
                   nleaf[i] * SLEAF * SLEAF);
    }
    if (verbose)
        printf("zones: leaf size 2^-%d = %.3e, total leaves %ld, total leaf area %.6f (cell area %.6f), boxes visited "
               "%ld\n",
               leaflog, SLEAF, tot, tot * SLEAF * SLEAF, Acell, nboxes);
    return tot;
}

// ---------- RNG ----------
static uint64_t rs[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rnext(void) {
    uint64_t r = rotl(rs[0] + rs[3], 23) + rs[0], t = rs[1] << 17;
    rs[2] ^= rs[0];
    rs[3] ^= rs[1];
    rs[1] ^= rs[2];
    rs[0] ^= rs[3];
    rs[2] ^= t;
    rs[3] = rotl(rs[3], 45);
    return r;
}
static void rseed(uint64_t s) {
    for (int i = 0; i < 4; i++) {
        s += 0x9e3779b97f4a7c15ULL;
        uint64_t z = s;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rs[i] = z ^ (z >> 31);
    }
}
static inline double runif(void) { return ((rnext() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: clash_direct file.six det m | plain N seed | selftest n\n");
        return 1;
    }
    load(argv[1]);
    argv++;
    argc--;
    int leaflog = 12;
    {
        const char *e = getenv("LEAFLOG");
        if (e)
            leaflog = atoi(e);
    }
    if (getenv("NOCULL"))
        NOCULL = atoi(getenv("NOCULL"));
    if (getenv("GLOBAL"))
        GLOBALP = atoi(getenv("GLOBAL"));
    if (NOCULL || GLOBALP)
        printf("# NOCULL=%d GLOBAL=%d LEAFLOG=%d\n", NOCULL, GLOBALP, leaflog);
    printf("# cell area A = %.15f, N = %d, max edge length = %.6f\n", Acell, NP, sqrt(EL2));
    if (!strcmp(argv[1], "zones")) {
        build_zones(leaflog, 1);
        for (int i = 0; i < NP; i++) {
            printf("  targets of poly %d (col %d):", i, bcol[i]);
            for (int t = 0; t < ntg[i]; t++)
                printf(" (%d;%d,%d)", tg[i][t].q, tg[i][t].a, tg[i][t].b);
            printf("\n");
        }
    } else if (!strcmp(argv[1], "selftest")) {
        int n = atoi(argv[2]);
        int M = 400000;
        build_zones(leaflog, 0);
        rseed(777);
        double maxdiff = 0;
        int npos = 0;
        double sumA = 0, sumB = 0;
        for (int it = 0; it < n; it++) {
            int i = rnext() % NP;
            if (!nleaf[i] || bcol[i] < 0)
                continue;
            Leaf *lf = &leaves[i][rnext() % nleaf[i]];
            double x = lf->x0 + runif() * SLEAF, y = lf->y0 + runif() * SLEAF;
            for (int t = 0; t < ntg[i]; t++) {
                double a = arclen(&tg[i][t], x, y);
                long cnt = 0;
                if (hypot(x - tg[i][t].cx, y - tg[i][t].cy) < 1.6 + tg[i][t].r)
                    for (int m = 0; m < M; m++) {
                        double th = -M_PI + (m + 0.5) * TWO_PI / M;
                        cnt += pip(&tg[i][t], x + cos(th), y + sin(th));
                    }
                double b = cnt * TWO_PI / M;
                double d = fabs(a - b);
                if (d > maxdiff)
                    maxdiff = d;
                if (a > 0)
                    npos++;
                sumA += a;
                sumB += b;
            }
        }
        printf("selftest: %d points x all targets; cases with arc>0: %d; max |exact arc - brute force arc (%d angles)| "
               "= %.3e (resolution %.3e); sums %.9f vs %.9f; alternation failures %ld\n",
               n, npos, M, maxdiff, TWO_PI / M, sumA, sumB, nbad_alt);
    } else if (!strcmp(argv[1], "det")) {
        int m = atoi(argv[2]);
        build_zones(leaflog, 0);
        double h = SLEAF / m;
        double tot_self = 0, tot_other = 0, suppA = 0;
        long nev = 0;
        static double acc[64][64];
        static double xs[2048];
        int plo = getenv("PLO") ? atoi(getenv("PLO")) : 0, phi = getenv("PHI") ? atoi(getenv("PHI")) : NP;
        for (int i = plo; i < phi; i++)
            if (bcol[i] >= 0) {
                const Copy *P = &base[i];
                int idx = 0;
                double pself = 0, poth = 0;
                while (idx < nleaf[i]) {
                    int e = idx;
                    double y0 = leaves[i][idx].y0;
                    while (e < nleaf[i] && leaves[i][e].y0 == y0)
                        e++;
                    for (int jr = 0; jr < m; jr++) {
                        double y = y0 + (jr + 0.5) * h;
                        int nx = 0;
                        if (y <= P->by0 || y >= P->by1)
                            continue;
                        for (int j = 0; j < P->k; j++) {
                            double ay = P->y[j], by = P->y[j + 1];
                            if ((ay > y) != (by > y))
                                xs[nx++] = P->x[j] + (y - ay) / (by - ay) * (P->x[j + 1] - P->x[j]);
                        }
                        qsort(xs, nx, sizeof(double), cmpd);
                        for (int l = idx; l < e; l++) {
                            double lx0 = leaves[i][l].x0, lx1 = lx0 + SLEAF;
                            for (int u = 0; u + 1 < nx; u += 2) {
                                double lo = xs[u] > lx0 ? xs[u] : lx0, hi = xs[u + 1] < lx1 ? xs[u + 1] : lx1;
                                if (hi <= lo)
                                    continue;
                                int n = (int)ceil((hi - lo) / h - 1e-9);
                                if (n < 1)
                                    n = 1;
                                double w = (hi - lo) / n;
                                long g0 = 0;
                                if (GLOBALP) {
                                    g0 = (long)floor(lo / h);
                                    long g1 = (long)ceil(hi / h);
                                    n = (int)(g1 - g0);
                                }
                                for (int p = 0; p < n; p++) {
                                    double x = lo + (p + 0.5) * w, Ls = 0, Lo = 0;
                                    if (GLOBALP) {
                                        double a = (g0 + p) * h, b = (g0 + p + 1) * h;
                                        if (a < lo)
                                            a = lo;
                                        if (b > hi)
                                            b = hi;
                                        if (b <= a)
                                            continue;
                                        x = 0.5 * (a + b);
                                        w = b - a;
                                    }
                                    for (int t = 0; t < ntg[i]; t++) {
                                        double a = arclen(&tg[i][t], x, y);
                                        if (a != 0.0) {
                                            acc[i][t] += a * w * h;
                                            if (t == selfidx[i])
                                                Ls += a;
                                            else
                                                Lo += a;
                                        }
                                    }
                                    nev++;
                                    pself += Ls * w * h;
                                    poth += Lo * w * h;
                                    if (Ls + Lo > 0)
                                        suppA += w * h;
                                }
                            }
                        }
                    }
                    idx = e;
                }
                tot_self += pself;
                tot_other += poth;
                printf("  poly %2d col %d: int L (same polygon) = %.9e, (other polygons) = %.9e\n", i, bcol[i], pself,
                       poth);
            }
        double I = tot_self + tot_other;
        printf("DET m=%d h=%.6e evals=%ld support_area=%.9e  intL=%.12e  p=%.12e  p_self=%.12e  p_other=%.12e  "
               "altfail=%ld\n",
               m, h, nev, suppA, I, I / (TWO_PI * Acell), tot_self / (TWO_PI * Acell), tot_other / (TWO_PI * Acell),
               nbad_alt);
        if (argc > 3)
            for (int i = 0; i < NP; i++)
                for (int t = 0; t < ntg[i]; t++)
                    if (acc[i][t] > 0)
                        printf("  pair P=%d Q=(%d;%d,%d) col %d: share %.6f%%  (p part %.6e)\n", i, tg[i][t].q,
                               tg[i][t].a, tg[i][t].b, bcol[i], 100 * acc[i][t] / I, acc[i][t] / (TWO_PI * Acell));
    } else if (!strcmp(argv[1], "plain")) {
        // plain Monte Carlo over the whole cell, no zone logic: x = sU + tW, locate its polygon copy, exact L(x)
        long N = atol(argv[2]);
        rseed(strtoull(argv[3], 0, 10));
        int nc = 0;
        static Copy all[400];
        for (int q = 0; q < NP; q++)
            for (int a = -2; a <= 2; a++)
                for (int b = -2; b <= 2; b++)
                    make_copy(&all[nc++], q, a, b);
        double s1 = 0, s2 = 0, sself = 0;
        long npos = 0, nloc = 0;
        int last = 0;
        for (long it = 0; it < N; it++) {
            double s = runif(), t = runif();
            double x = s * Ux + t * Wx, y = s * Uy + t * Wy;
            int found = -1;
            if (pip(&all[last], x, y))
                found = last;
            else
                for (int c = 0; c < nc; c++)
                    if (pip(&all[c], x, y)) {
                        found = c;
                        break;
                    }
            if (found < 0)
                continue;
            nloc++;
            last = found;
            int i = all[found].q;
            if (bcol[i] < 0)
                continue;
            double xb = x - all[found].a * Ux - all[found].b * Wx, yb = y - all[found].a * Uy - all[found].b * Wy;
            double L = 0, Ls = 0;
            for (int tt = 0; tt < ntg[i]; tt++) {
                double a = arclen(&tg[i][tt], xb, yb);
                L += a;
                if (tt == selfidx[i])
                    Ls += a;
            }
            s1 += L;
            s2 += L * L;
            sself += Ls;
            if (L > 0)
                npos++;
        }
        double mean = s1 / N, var = s2 / N - mean * mean, se = sqrt(var / N);
        printf("PLAIN N=%ld located=%ld clash_points(L>0)=%ld support fraction=%.6e\n", N, nloc, npos,
               (double)npos / N);
        printf("PLAIN exactL: p=%.9e  se=%.3e  rel=%.4f%%  self share=%.5f  sums: %.17g %.17g %.17g altfail=%ld\n",
               mean / TWO_PI, se / TWO_PI, 100 * se / mean, sself / s1, s1, s2, sself, nbad_alt);
    }
    return 0;
}
