// The interval pair D = ±[u, 2u-1] in Z_p, the pullback of R* = ±(1/sqrt60, 2/sqrt60) from the circle.
// D is sum-free iff 3(2u-1) <= p-1.  For every prime p in [lo, hi] and u in {u0-1, u0, u0+1}, u0 = round(p/sqrt60), computes
// exactly the minimum over all r != 0 of p^2 T(r) = sum_{x in D} (p - 2|rx mod p|) and keeps the best u.
// Prints one line per prime and a summary of the primes where the best u does not beat 1/18.  usage: intervalpair lo hi
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int isprime(long long n) { if (n < 2) return 0; for (long long q = 2; q * q <= n; q++) if (n % q == 0) return 0; return 1; }
long long minT(long long p, long long u, long long *argr) {
    long long v = 2 * u - 1, best = -1;
    if (u < 1 || 3 * v > p - 1) return -1;
    for (long long r = 1; r <= (p - 1) / 2; r++) {
        long long t = 0;
        for (long long x = u; x <= v; x++) { long long y = r * x % p; long long dy = y < p - y ? y : p - y; t += 2 * (p - 2 * dy); }
        if (best < 0 || t < best) { best = t; *argr = r; }
    }
    return best;
}
int main(int argc, char **argv) {
    long long lo = atoll(argv[1]), hi = atoll(argv[2]); int n = 0, bad = 0; double worst = 1; long long wp = 0;
    for (long long p = lo; p <= hi; p++) if (isprime(p)) {
        long long u0 = llround(p / sqrt(60.0)), bt = -1, bu = 0, br = 0, ar = 0;
        for (long long u = u0 - 1; u <= u0 + 1; u++) { long long t = minT(p, u, &ar); if (t > bt) { bt = t; bu = u; br = ar; } }
        n++; double val = (double)bt / ((double)p * p);
        printf("p=%lld u=%lld |D|=%lld min p^2 T = %lld (at r=%lld) = %.6f%s\n", p, bu, 2 * bu, bt, br, val, 18 * bt > p * p ? "" : "  <= 1/18");
        if (18 * bt <= p * p) bad++;
        if (val - 1.0 / 18 < worst) { worst = val - 1.0 / 18; wp = p; }
    }
    printf("# primes in [%lld,%lld]: %d; primes where no u beats 1/18: %d; smallest min T - 1/18 = %.6f (p=%lld); 5/6 - sqrt(15)/5 = %.6f\n",
           lo, hi, n, bad, worst, wp, 5.0 / 6 - sqrt(15.0) / 5);
}
