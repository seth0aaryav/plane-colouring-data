/*
 * TabuCol: local search for a proper k-colouring (Hertz & de Werra, 1987).
 *
 * Input file:  n m k fixed_count
 *              fixed_count lines "v c"   (vertices whose colour may never change, e.g. the fixed triangle)
 *              m lines "u v"             (edges, 0-based)
 *              optional: n integers      (starting colours, -1 = choose greedily)
 * Output:      "OK" and n colours on success, or "FAIL best_conflicts" after max_iter moves.
 * A colouring printed after "OK" has no conflicting edge; tools/cegar_disk.py re-checks it anyway.
 *
 * Usage: tabucol INPUT OUTPUT max_iter seed
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned long long rs;
static unsigned rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 11); }

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: tabucol INPUT OUTPUT max_iter seed\n"); return 2; }
    FILE *f = fopen(argv[1], "r");
    if (!f) return 2;
    long long maxit = atoll(argv[3]);
    rs = 88172645463325252ULL ^ (unsigned long long)atoll(argv[4]) * 2654435761ULL;
    int n, m, k, nf;
    if (fscanf(f, "%d %d %d %d", &n, &m, &k, &nf) != 4) return 2;
    int *fixedc = malloc(sizeof(int) * n);
    for (int i = 0; i < n; i++) fixedc[i] = -1;
    for (int i = 0; i < nf; i++) { int v, c; if (fscanf(f, "%d %d", &v, &c) != 2) return 2; fixedc[v] = c; }
    int *eu = malloc(sizeof(int) * m), *ev = malloc(sizeof(int) * m), *deg = calloc(n, sizeof(int));
    for (int i = 0; i < m; i++) { if (fscanf(f, "%d %d", &eu[i], &ev[i]) != 2) return 2; deg[eu[i]]++; deg[ev[i]]++; }
    int *start = malloc(sizeof(int) * (n + 1)), *adj = malloc(sizeof(int) * 2 * m), *pos = calloc(n, sizeof(int));
    start[0] = 0;
    for (int i = 0; i < n; i++) start[i + 1] = start[i] + deg[i];
    for (int i = 0; i < m; i++) { adj[start[eu[i]] + pos[eu[i]]++] = ev[i]; adj[start[ev[i]] + pos[ev[i]]++] = eu[i]; }
    int *col = malloc(sizeof(int) * n);
    for (int i = 0; i < n; i++) { int c; col[i] = (fscanf(f, "%d", &c) == 1) ? c : -1; }
    fclose(f);
    for (int i = 0; i < n; i++) if (fixedc[i] >= 0) col[i] = fixedc[i];
    /* greedy for uncoloured vertices */
    for (int i = 0; i < n; i++) if (col[i] < 0 || col[i] >= k) {
        int cnt[64] = {0};
        for (int j = start[i]; j < start[i + 1]; j++) if (col[adj[j]] >= 0 && col[adj[j]] < k) cnt[col[adj[j]]]++;
        int b = 0; for (int c = 1; c < k; c++) if (cnt[c] < cnt[b]) b = c;
        col[i] = b;
    }
    int *gam = calloc((size_t)n * k, sizeof(int));          /* gam[v*k+c] = neighbours of v with colour c */
    long long *tabu = calloc((size_t)n * k, sizeof(long long));
    for (int v = 0; v < n; v++) for (int j = start[v]; j < start[v + 1]; j++) gam[v * k + col[adj[j]]]++;
    int conf = 0;
    for (int i = 0; i < m; i++) if (col[eu[i]] == col[ev[i]]) conf++;
    int *cv = malloc(sizeof(int) * n), *cpos = malloc(sizeof(int) * n), ncv = 0;   /* conflicting vertices */
    for (int v = 0; v < n; v++) { cpos[v] = -1; if (gam[v * k + col[v]] > 0 && fixedc[v] < 0) { cpos[v] = ncv; cv[ncv++] = v; } }
    int best = conf;
    long long it;
    for (it = 0; it < maxit && conf > 0; it++) {
        int bd = 1 << 30, bv = -1, bc = -1, ties = 0;
        for (int t = 0; t < ncv; t++) {
            int v = cv[t], cur = gam[v * k + col[v]];
            for (int c = 0; c < k; c++) {
                if (c == col[v]) continue;
                int d = gam[v * k + c] - cur;
                int tab = tabu[v * k + c] > it;
                if (tab && !(conf + d < best)) continue;             /* aspiration */
                if (d < bd) { bd = d; bv = v; bc = c; ties = 1; }
                else if (d == bd && (rnd() % (++ties)) == 0) { bv = v; bc = c; }
            }
        }
        if (bv < 0) { int v = cv[rnd() % ncv]; bv = v; bc = (col[v] + 1 + rnd() % (k - 1)) % k; bd = gam[v * k + bc] - gam[v * k + col[v]]; }
        int old = col[bv];
        col[bv] = bc;
        conf += bd;
        tabu[bv * k + old] = it + (long long)(0.6 * conf) + (rnd() % 10) + 1;
        for (int j = start[bv]; j < start[bv + 1]; j++) {
            int u = adj[j];
            gam[u * k + old]--; gam[u * k + bc]++;
        }
        /* update conflicting-vertex list for bv and its neighbours */
        for (int j = start[bv] - 1; j < start[bv + 1]; j++) {
            int u = (j < start[bv]) ? bv : adj[j];
            if (fixedc[u] >= 0) continue;
            int isc = gam[u * k + col[u]] > 0;
            if (isc && cpos[u] < 0) { cpos[u] = ncv; cv[ncv++] = u; }
            else if (!isc && cpos[u] >= 0) { int p = cpos[u], w = cv[--ncv]; cv[p] = w; cpos[w] = p; cpos[u] = -1; }
        }
        if (conf < best) best = conf;
    }
    FILE *o = fopen(argv[2], "w");
    if (conf == 0) {
        for (int i = 0; i < m; i++) if (col[eu[i]] == col[ev[i]]) { fprintf(o, "FAIL internal\n"); fclose(o); return 1; }
        fprintf(o, "OK %lld\n", it);
        for (int i = 0; i < n; i++) fprintf(o, "%d\n", col[i]);
    } else fprintf(o, "FAIL %d\n", best);
    fclose(o);
    return 0;
}
