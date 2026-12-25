// Certified branch and bound for Conjecture K on unions of K symmetric pairs of arcs (generalizes twopair.c):
//   R = ∪_i ±(a_i, b_i),  0 <= a_i, b_i <= 1/2  (pair i empty when b_i <= a_i),  a_1 <= a_2 <= ... <= a_K.
// Claim checked: every such sum-free R has min_m T_R(m) <= v* + EPS, v* = 5/6 - sqrt(15)/5. A box of endpoints is closed when
//   (i)  its inner set ∪ ±(hi a_i, lo b_i) is not sum-free (positive overlap with its own sumset), or
//   (ii) U = min( mu_out/2 , min_{m<=M} T_out(m) ) <= v* + EPS, where T_out, mu_out belong to the merged outer union ∪ ±(lo a_i, hi b_i)
//        (T is monotone under inclusion since 1-2||t|| >= 0; min_m T_R(m) <= mu(R)/2 for every R).
// usage: kpair K EPS M slices id nproc [WMIN]   (slices of a_1; boxes narrower than WMIN, default 1e-9, are reported as unresolved)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define KMAX 4
static double EPS, VSTAR, WMIN = 1e-9; static int M, K;
static double G(double y) { double f = floor(y), u = y - f; return f / 2 + (u <= 0.5 ? u - u * u : u * u - u + 0.5); }
static double ov(double x, double y, double u, double v) {
    double s = 0; for (int n = -2; n <= 2; n++) { double lo = x > u + n ? x : u + n, hi = y < v + n ? y : v + n; if (hi > lo) s += hi - lo; } return s; }
static int notsumfree(const double *a, const double *b) {
    double A[KMAX], B[KMAX]; int k = 0;
    for (int i = 0; i < K; i++) if (b[i] > a[i]) { A[k] = a[i]; B[k] = b[i]; k++; }
    for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) {
        double xs[2], ys[2]; int c = 0;
        xs[c] = A[i] - B[j]; ys[c] = B[i] - A[j]; c++;
        if (i <= j) { xs[c] = A[i] + A[j]; ys[c] = B[i] + B[j]; c++; }
        for (int q = 0; q < c; q++) for (int l = 0; l < k; l++)
            if (ov(xs[q], ys[q], A[l], B[l]) + ov(xs[q], ys[q], -B[l], -A[l]) > 1e-12) return 1;
    }
    return 0;
}
static double upper(const double *lo, const double *hi) {
    double al[KMAX], bl[KMAX]; int k = 0;
    for (int i = 0; i < K; i++) { double x = lo[2 * i], y = hi[2 * i + 1]; if (y > x) { al[k] = x; bl[k] = y; k++; } }
    for (int i = 1; i < k; i++) for (int j = i; j > 0 && al[j] < al[j - 1]; j--) { double t = al[j]; al[j] = al[j - 1]; al[j - 1] = t; t = bl[j]; bl[j] = bl[j - 1]; bl[j - 1] = t; }
    int n = 0; for (int i = 0; i < k; i++) { if (n && al[i] <= bl[n - 1]) { if (bl[i] > bl[n - 1]) bl[n - 1] = bl[i]; } else { al[n] = al[i]; bl[n] = bl[i]; n++; } }
    double mu = 0; for (int i = 0; i < n; i++) mu += 2 * (bl[i] - al[i]);
    double U = mu / 2;
    for (int m = 1; m <= M && U > VSTAR + EPS; m++) {
        double t = 0; for (int i = 0; i < n; i++) t += 2 * (G(m * bl[i]) - G(m * al[i])) / m;
        if (t < U) U = t;
    }
    return U;
}
int main(int argc, char **argv) {
    K = atoi(argv[1]); EPS = atof(argv[2]); M = atoi(argv[3]); int S = atoi(argv[4]), id = atoi(argv[5]), np = atoi(argv[6]); if (argc > 7) WMIN = atof(argv[7]);
    if (K < 1 || K > KMAX) return 1;
    VSTAR = 5.0 / 6 - sqrt(15.0) / 5;
    int D = 2 * K; static double stk[20000][2 * 2 * KMAX];
    long long nodes = 0, infeas = 0, bound = 0, unres = 0; double worstU = 0, wb[2 * 2 * KMAX] = {0};
    for (int s = id; s < S; s += np) {
        int sp = 0;
        for (int d = 0; d < D; d++) { stk[0][d] = 0; stk[0][D + d] = 0.5; }
        stk[0][0] = 0.5 * s / S; stk[0][D] = 0.5 * (s + 1) / S; sp = 1;
        while (sp) {
            sp--; double lo[2 * KMAX], hi[2 * KMAX]; for (int d = 0; d < D; d++) { lo[d] = stk[sp][d]; hi[d] = stk[sp][D + d]; }
            nodes++;
            int bad = 0; for (int i = 0; i + 1 < K; i++) if (lo[2 * i] > hi[2 * i + 2]) bad = 1;   // a_1 <= a_2 <= ...
            if (bad) continue;
            double ia[KMAX], ib[KMAX]; for (int i = 0; i < K; i++) { ia[i] = hi[2 * i]; ib[i] = lo[2 * i + 1]; }
            if (notsumfree(ia, ib)) { infeas++; continue; }
            double U = upper(lo, hi);
            if (U <= VSTAR + EPS) { bound++; continue; }
            int best = -1; double w = 0;
            for (int i = 0; i < K; i++) {
                if (hi[2 * i + 1] <= lo[2 * i]) continue;
                for (int d = 2 * i; d < 2 * i + 2; d++) if (hi[d] - lo[d] > w) { w = hi[d] - lo[d]; best = d; }
            }
            if (best < 0 || w < WMIN) { unres++; if (U > worstU) { worstU = U; for (int d = 0; d < D; d++) { wb[d] = lo[d]; wb[D + d] = hi[d]; } } continue; }
            double mid = 0.5 * (lo[best] + hi[best]);
            if (sp + 2 > 20000) { fprintf(stderr, "stack overflow\n"); return 1; }
            for (int h = 0; h < 2; h++) {
                for (int d = 0; d < D; d++) { stk[sp][d] = lo[d]; stk[sp][D + d] = hi[d]; }
                if (h == 0) stk[sp][D + best] = mid; else stk[sp][best] = mid;
                sp++;
            }
        }
    }
    printf("K %d id %d/%d slices %d EPS %.1e M %d: nodes %lld, closed infeasible %lld, closed by bound %lld, unresolved %lld",
           K, id, np, S, EPS, M, nodes, infeas, bound, unres);
    if (unres) { printf(" (worst U - v* = %.3e at", worstU - VSTAR); for (int d = 0; d < D; d++) printf(" [%.5f,%.5f]", wb[d], wb[D + d]); printf(")"); }
    printf("\n");
    return 0;
}
