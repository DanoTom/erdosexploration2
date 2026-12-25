// Check of Corollary K1 in Z_p: for every prime lo <= p <= hi and every symmetric sum-free D = ±[u, w], 1 <= u <= w <= (p-1)/2
// (up to dilation these are all D = ±P with P an arithmetic progression), compute min over all r != 0 of T(r) = (1/p) sum_{s in D} (1 - 2||rs/p||)
// exactly in integers (p * T * p = sum of (p - 2|rs mod p|_sym)), and check
//   (a) min T <= 2/25 always, and (b) min T <= v* + (p + 2)/p^2 whenever u >= p/12 (the bound proved in the text), v* = 5/6 - sqrt(15)/5.
// Also checks that sum-free <=> w <= 2u - 1 and (3w < p or 3u > p), against a direct test.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int isprime(int n) { if (n < 2) return 0; for (int d = 2; d * d <= n; d++) if (n % d == 0) return 0; return 1; }
int main(int argc, char **argv) {
    int lo = atoi(argv[1]), hi = atoi(argv[2]); double vs = 5.0 / 6 - sqrt(15.0) / 5;
    long long sets = 0, bad_a = 0, bad_b = 0, bad_sf = 0; double worst_b = -1, worst_a = 0; int wp = 0, wu = 0, ww = 0;
    for (int p = lo; p <= hi; p++) {
        if (!isprime(p) || p < 5) continue;
        int h = (p - 1) / 2;
        long long *pre = malloc(sizeof(long long) * (size_t)p * (h + 1));   // pre[r*(h+1)+s] = sum_{t=1..s} (p - 2*dist(rt))
        for (int r = 1; r < p; r++) { long long acc = 0; pre[(long long)r * (h + 1)] = 0;
            for (int t = 1; t <= h; t++) { int x = (int)((long long)r * t % p); int dd = x < p - x ? x : p - x; acc += p - 2 * dd; pre[(long long)r * (h + 1) + t] = acc; } }
        char *in = calloc(p, 1);
        for (int u = 1; u <= h; u++) for (int w = u; w <= h; w++) {
            int formula = (w <= 2 * u - 1) && (3 * w < p || 3 * u > p);
            // direct sum-free test: D = ±[u,w]; s + t in D for some s, t in D?  (s, t range over ±[u,w])
            for (int x = 0; x < p; x++) in[x] = 0;
            for (int x = u; x <= w; x++) { in[x] = 1; in[p - x] = 1; }
            int sf = 1;
            for (int s = 1; s < p && sf; s++) if (in[s]) for (int t = s; t < p; t++) if (in[t] && in[(s + t) % p]) { sf = 0; break; }
            if (sf != formula) bad_sf++;
            if (!sf) continue;
            sets++;
            long long best = -1;
            for (int r = 1; r < p; r++) { long long v = 2 * (pre[(long long)r * (h + 1) + w] - pre[(long long)r * (h + 1) + u - 1]); if (best < 0 || v < best) best = v; }
            double T = (double)best / ((double)p * p);
            if (T > 0.08) bad_a++;
            if (T > worst_a) worst_a = T;
            if (12 * u >= p) { double g = T - (vs + (double)(p + 2) / ((double)p * p)); if (g > 0) bad_b++; if (g > worst_b || worst_b == -1) { worst_b = g; wp = p; wu = u; ww = w; } }
        }
        free(pre); free(in);
    }
    printf("primes %d..%d: %lld sum-free sets ±[u,w]; sum-free formula mismatches %lld; (a) min T > 2/25: %lld (largest min T %.6f); (b) violations %lld, largest min T - bound = %.6f at p=%d [%d,%d]\n",
           lo, hi, sets, bad_sf, bad_a, worst_a, bad_b, worst_b, wp, wu, ww);
    return 0;
}
