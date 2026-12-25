// Discretized exhaustive check of Theorem K1+ (sixth part). For c and lambda, split Lo = (c, c + lambda) and Hi = (2c, 2c + lambda)
// into n cells of width h = lambda/n. A set E = L ∪ (c + lambda, 2c) ∪ H with L a union of Lo cells and H the Hi cells not hit by L + L
// (cells i + j and i + j + 1 for i, j in L) is sum-free in R, so R = ±E is sum-free in T (E ⊂ (0, 1/3), 2c + lambda < 3c).
// For every L (2^n of them) compute T(2), T(3) and min_{m<=MM} T exactly, and report the largest min(T(2), T(3)) and min_m T.
// usage: klocal c lambda n MM   (n <= 26: it tries all 2^n sets L)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double G(double y) { double f = floor(y), u = y - f; return f / 2 + (u <= 0.5 ? u - u * u : u * u - u + 0.5); }
static double Tint(double a, double b, int m) { return 2 * (G(m * b) - G(m * a)) / m; }
int main(int argc, char **argv) {
    double c = atof(argv[1]), lam = atof(argv[2]); int n = atoi(argv[3]), MM = atoi(argv[4]);
    double h = lam / n, vs = 5.0 / 6 - sqrt(15.0) / 5;
    double *lo = malloc(sizeof(double) * n * (MM + 1)), *hi = malloc(sizeof(double) * n * (MM + 1)), *mid = malloc(sizeof(double) * (MM + 1));
    for (int m = 1; m <= MM; m++) {
        mid[m] = Tint(c + lam, 2 * c, m);
        for (int i = 0; i < n; i++) { lo[i * (MM + 1) + m] = Tint(c + i * h, c + (i + 1) * h, m); hi[i * (MM + 1) + m] = Tint(2 * c + i * h, 2 * c + (i + 1) * h, m); }
    }
    double best23 = -1, bestall = -1; unsigned bL23 = 0, bLall = 0;
    unsigned full = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    for (unsigned long long L = 0; L <= full; L++) {
        unsigned long long forb = 0;
        for (int i = 0; i < n; i++) if (L >> i & 1) forb |= (L << i) | (L << (i + 1));
        unsigned long long H = ~forb & full;
        double t2 = mid[2], t3 = mid[3];
        for (int i = 0; i < n; i++) { if (L >> i & 1) { t2 += lo[i * (MM + 1) + 2]; t3 += lo[i * (MM + 1) + 3]; } if (H >> i & 1) { t2 += hi[i * (MM + 1) + 2]; t3 += hi[i * (MM + 1) + 3]; } }
        double m23 = t2 < t3 ? t2 : t3;
        if (m23 > best23) { best23 = m23; bL23 = L; }
        if (m23 > bestall) {   // min over all m can only be <= m23, so only then is it worth computing
            double mn = m23;
            for (int m = 1; m <= MM && mn > bestall; m++) {
                double t = mid[m];
                for (int i = 0; i < n; i++) { if (L >> i & 1) t += lo[i * (MM + 1) + m]; if (H >> i & 1) t += hi[i * (MM + 1) + m]; }
                if (t < mn) mn = t;
            }
            if (mn > bestall) { bestall = mn; bLall = L; }
        }
    }
    printf("c %.5f lambda %.4f n %d: max min(T2,T3) = %.7f (minus v* %+.2e, L = %#x), max min_{m<=%d} T = %.7f (minus v* %+.2e)\n",
           c, lam, n, best23, best23 - vs, bL23, MM, bestall, bestall - vs);
    return 0;
}
