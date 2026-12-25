// Discretized exhaustive check of Theorem K1+ (sixth part) and of its fractional form (seventh part).
// For c and lambda, split Lo = (c, c + lambda) and Hi = (2c, 2c + lambda) into n cells of width h = lambda/n.
// A function h takes a value in {0, 1/(LV-1), ..., 1} on each Lo cell, the value 1 on the middle (c + lambda, 2c), and on Hi cell k
// the largest value allowed by property P1 used in the proof: h(Hi_k) <= 1 - h(Lo_j) whenever h(Lo_i) > 0 and k = i + j or i + j + 1.
// With LV = 2 (the default) these are the sets E = L ∪ (c + lambda, 2c) ∪ H of the sixth part, which are sum-free.
// For every choice on Lo (LV^n of them) compute T(2), T(3) and min_{m<=MM} T exactly, and report the largest min(T(2), T(3)) and min_m T.
// usage: klocal c lambda n MM [LV]   (LV^n assignments are tried; n <= 26 for LV = 2)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double G(double y) { double f = floor(y), u = y - f; return f / 2 + (u <= 0.5 ? u - u * u : u * u - u + 0.5); }
static double Tint(double a, double b, int m) { return 2 * (G(m * b) - G(m * a)) / m; }
int main(int argc, char **argv) {
    double c = atof(argv[1]), lam = atof(argv[2]); int n = atoi(argv[3]), MM = atoi(argv[4]), LV = argc > 5 ? atoi(argv[5]) : 2;
    double h = lam / n, vs = 5.0 / 6 - sqrt(15.0) / 5;
    double *lo = malloc(sizeof(double) * n * (MM + 1)), *hi = malloc(sizeof(double) * n * (MM + 1)), *mid = malloc(sizeof(double) * (MM + 1));
    for (int m = 1; m <= MM; m++) {
        mid[m] = Tint(c + lam, 2 * c, m);
        for (int i = 0; i < n; i++) { lo[i * (MM + 1) + m] = Tint(c + i * h, c + (i + 1) * h, m); hi[i * (MM + 1) + m] = Tint(2 * c + i * h, 2 * c + (i + 1) * h, m); }
    }
    double best23 = -1, bestall = -1; int *dig = calloc(n, sizeof(int)), *b23 = calloc(n, sizeof(int));
    double *vl = malloc(sizeof(double) * n), *vh = malloc(sizeof(double) * n);
    for (;;) {
        for (int i = 0; i < n; i++) { vl[i] = (double)dig[i] / (LV - 1); vh[i] = 1; }
        for (int i = 0; i < n; i++) if (dig[i]) for (int j = 0; j < n; j++) {
            double cap = 1 - vl[j];
            if (i + j < n && vh[i + j] > cap) vh[i + j] = cap;
            if (i + j + 1 < n && vh[i + j + 1] > cap) vh[i + j + 1] = cap;
        }
        double t2 = mid[2], t3 = mid[3];
        for (int i = 0; i < n; i++) { t2 += vl[i] * lo[i * (MM + 1) + 2] + vh[i] * hi[i * (MM + 1) + 2]; t3 += vl[i] * lo[i * (MM + 1) + 3] + vh[i] * hi[i * (MM + 1) + 3]; }
        double m23 = t2 < t3 ? t2 : t3;
        if (m23 > best23) { best23 = m23; for (int i = 0; i < n; i++) b23[i] = dig[i]; }
        if (m23 > bestall) {   // min over all m can only be <= m23, so only then is it worth computing
            double mn = m23;
            for (int m = 1; m <= MM && mn > bestall; m++) {
                double t = mid[m];
                for (int i = 0; i < n; i++) t += vl[i] * lo[i * (MM + 1) + m] + vh[i] * hi[i * (MM + 1) + m];
                if (t < mn) mn = t;
            }
            if (mn > bestall) bestall = mn;
        }
        int i = 0; while (i < n && dig[i] == LV - 1) dig[i++] = 0;   // next assignment, in base LV
        if (i == n) break;
        dig[i]++;
    }
    if (LV == 2) { unsigned L = 0; for (int i = 0; i < n; i++) L |= (unsigned)b23[i] << i;
        printf("c %.5f lambda %.4f n %d: max min(T2,T3) = %.7f (minus v* %+.2e, L = %#x), max min_{m<=%d} T = %.7f (minus v* %+.2e)\n",
               c, lam, n, best23, best23 - vs, L, MM, bestall, bestall - vs); }
    else { char s[64]; for (int i = 0; i < n; i++) s[i] = '0' + b23[i]; s[n] = 0;
        printf("c %.5f lambda %.4f n %d, %d levels: max min(T2,T3) = %.7f (minus v* %+.2e, h on Lo = %s/%d), max min_{m<=%d} T = %.7f (minus v* %+.2e)\n",
               c, lam, n, LV, best23, best23 - vs, s, LV - 1, MM, bestall, bestall - vs); }
    return 0;
}
