/*
 * halves_exhaustive.c -- pilot for Erdos Problem #128.
 *
 * Reads graphs in graph6 format on stdin (e.g. from `geng -t n`, which
 * outputs all triangle-free graphs on n vertices up to isomorphism) and, for
 * every graph G, computes exactly
 *
 *     h(G) = min { e(G[S]) : S subset of V(G), |S| = floor(n/2) }
 *
 * by enumerating all floor(n/2)-subsets (Gosper's hack).  It checks the
 * conjectured inequality 50 * h(G) <= n^2 (integer arithmetic, no floats),
 * verifies that each input graph really is triangle-free, and prints:
 *
 *     n  graphs  max_h  violations  [graph6 of one maximiser]
 *
 * Exit status 0 iff no violation and every graph was triangle-free.
 * Limits: n <= 32 (bitmasks in uint32_t).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int parse_g6(const char *s, int *n, uint32_t *adj) {
    const unsigned char *p = (const unsigned char *)s;
    if (*p == '>') return -1;           /* header line, skip */
    if (*p < 63 || *p > 126 || *p == 126) return -2;
    *n = *p++ - 63;
    if (*n > 32) return -3;
    for (int i = 0; i < *n; i++) adj[i] = 0;
    int bit = 0, val = 0, k = 6;
    for (int j = 1; j < *n; j++)
        for (int i = 0; i < j; i++) {
            if (k == 6) { if (*p < 63 || *p > 126) return -4; val = *p++ - 63; k = 0; }
            bit = (val >> (5 - k)) & 1; k++;
            if (bit) { adj[i] |= 1u << j; adj[j] |= 1u << i; }
        }
    return 0;
}

static int edges_in(const uint32_t *adj, int n, uint32_t S) {
    int e2 = 0;
    for (int v = 0; v < n; v++)
        if (S >> v & 1) e2 += __builtin_popcount(adj[v] & S);
    return e2 / 2;
}

int main(void) {
    char line[4096];
    uint32_t adj[32];
    int n = -1, maxh = -1, viol = 0, nontf = 0;
    long long count = 0;
    char best[4096] = "";
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0]) continue;
        int m;
        int r = parse_g6(line, &m, adj);
        if (r == -1) continue;
        if (r != 0) { fprintf(stderr, "bad graph6 line: %s\n", line); return 2; }
        if (n < 0) n = m;
        if (m != n) { fprintf(stderr, "mixed orders\n"); return 2; }
        /* triangle check */
        for (int u = 0; u < n; u++)
            for (int v = u + 1; v < n; v++)
                if ((adj[u] >> v & 1) && (adj[u] & adj[v])) { nontf++; goto done_tf; }
    done_tf:;
        int k = n / 2, h = 1 << 30;
        if (k == 0) h = 0;
        else {
            uint32_t S = (1u << k) - 1, lim = (n == 32) ? 0 : (1u << n);
            while (1) {
                int e = edges_in(adj, n, S);
                if (e < h) { h = e; if (h == 0) break; }
                uint32_t c = S & -S, rr = S + c;           /* Gosper's hack */
                if (rr == 0) break;
                S = (((rr ^ S) >> 2) / c) | rr;
                if (n < 32 && S >= lim) break;
            }
        }
        if (50LL * h > (long long)n * n) viol++;
        if (h > maxh) { maxh = h; strcpy(best, line); }
        count++;
    }
    printf("n=%d graphs=%lld max_h=%d bound_floor=%d violations=%d non_triangle_free=%d maximiser=%s\n",
           n, count, maxh, (n * n) / 50, viol, nontf, best);
    return (viol || nontf) ? 1 : 0;
}
