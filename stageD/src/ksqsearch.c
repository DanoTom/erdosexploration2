// Search near S_q(R*) for sum-free sets that beat the local corollary (seventh part).
// Cell model: N cells (i/N, (i+1)/N) of the circle; a union C of cells is sum-free iff no i, j, k in C with k = i + j or i + j + 1 (mod N).
// S = S_q(R*) = {x : qx in R*}. Start from the cells inside S, then simulated annealing over symmetric cell pairs {i, N-1-i}, keeping C sum-free
// and mu(S minus C) <= budget, to maximize f(C) = min(T(2q), T(3q)). The local corollary says f <= v* when budget <= 0.004.
// Also reports min_{m<=64} T at the best set found (Conjecture K says it is <= v* whatever the budget).
// usage: ksqsearch q N budget seconds seed [obj]
// obj = 0 (default): f = min(T(2q), T(3q)); obj = 1: f = T(2q) alone; obj = 2: f = T(3q) alone (positive controls: one character
// alone can beat v* near S, e.g. R_{0.125} has T(2) = 0.0625 and R_{0.135} has T(3) = 0.0699, both within 0.02 of R*).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define MM 64
static int OBJ;
static double F(double a, double b) { return OBJ == 1 ? a : OBJ == 2 ? b : (a < b ? a : b); }
static double G(double y) { double f = floor(y), u = y - f; return f / 2 + (u <= 0.5 ? u - u * u : u * u - u + 0.5); }
static unsigned long long rs;
static double rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 11) * (1.0 / 9007199254740992.0); }
int N, q; char *in; int *mem, *pos, nm;
static void add(int i) { in[i] = 1; pos[i] = nm; mem[nm++] = i; }
static void del(int i) { in[i] = 0; int p = pos[i], l = mem[--nm]; mem[p] = l; pos[l] = p; }
static int can_add(int a, int b) {   // is C + {a, b} sum-free, given C is?
    add(a); if (b != a) add(b);
    int ok = 1;
    for (int t = 0; t < 2 && ok; t++) { int c = t ? b : a;
        for (int k = 0; k < nm; k++) { int j = mem[k];
            if (in[(c + j) % N] || in[(c + j + 1) % N] || in[((c - j) % N + N) % N] || in[((c - j - 1) % N + N) % N]) { ok = 0; break; } } }
    if (b != a) del(b);
    del(a);
    return ok;
}
int main(int argc, char **argv) {
    q = atoi(argv[1]); N = atoi(argv[2]); double budget = atof(argv[3]), secs = atof(argv[4]); rs = 88172645463325252ULL ^ (unsigned long long)atoi(argv[5]) * 2654435761ULL; OBJ = argc > 6 ? atoi(argv[6]) : 0;
    double al = 1 / sqrt(60.0), vs = 5.0 / 6 - sqrt(15.0) / 5;
    in = calloc(N, 1); mem = malloc(sizeof(int) * N); pos = malloc(sizeof(int) * N);
    double *ov = calloc(N, sizeof(double)), *ci = malloc(sizeof(double) * N * (MM + 1));
    // overlap of each cell with S: S ∩ [0,1) is the union over k of ((al+k)/q, (2al+k)/q) and ((1-2al+k)/q, (1-al+k)/q)
    int nb = 0; double bd[64];
    for (int k = 0; k < q; k++) { double I[2][2] = {{(al + k) / q, (2 * al + k) / q}, {(1 - 2 * al + k) / q, (1 - al + k) / q}};
        for (int s = 0; s < 2; s++) { bd[nb++] = I[s][0]; bd[nb++] = I[s][1];
            for (int i = 0; i < N; i++) { double lo = fmax((double)i / N, I[s][0]), hi = fmin((double)(i + 1) / N, I[s][1]); if (hi > lo) ov[i] += hi - lo; } } }
    for (int i = 0; i < N; i++) for (int m = 1; m <= MM; m++) ci[i * (MM + 1) + m] = (G(m * (i + 1.0) / N) - G(m * (double)i / N)) / m;
    int m2 = 2 * q, m3 = 3 * q; double muS = 2 * al;   // mu(S_q(R*)) = mu(R*)
    // candidate pairs: cells within W of a boundary point of S (in [0, 1/2), with their mirror images), plus every cell now and then
    int W = (int)(0.03 * N) + 3; char *near = calloc(N, 1); int *cand = malloc(sizeof(int) * N), nc = 0;
    for (int t = 0; t < nb; t++) { int c0 = (int)floor(bd[t] * N); for (int d = -W; d <= W; d++) { int i = ((c0 + d) % N + N) % N; near[i < N - 1 - i ? i : N - 1 - i] = 1; } }
    for (int i = 0; i < N / 2 + (N & 1); i++) if (near[i]) cand[nc++] = i;
    double bestf = -1, bestlost = 0, bestK = 0; int bestout = 0; long long moves = 0; int restarts = 0;
    clock_t t0 = clock();
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < secs) {
        restarts++;
        for (int i = 0; i < N; i++) in[i] = 0;
        nm = 0;
        double lost = muS, T2 = 0, T3 = 0;
        for (int i = 0; i < N; i++) if (ov[i] > (1.0 - 1e-9) / N) { add(i); lost -= ov[i]; T2 += ci[i * (MM + 1) + m2]; T3 += ci[i * (MM + 1) + m3]; }
        double tau = 2e-4;
        for (long long it = 0; it < 400000; it++, moves++) {
            tau *= 0.99997;
            int i = rnd() < 0.97 ? cand[(int)(rnd() * nc)] : (int)(rnd() * (N / 2 + (N & 1))), j = N - 1 - i;
            double d2 = ci[i * (MM + 1) + m2] + (j != i ? ci[j * (MM + 1) + m2] : 0), d3 = ci[i * (MM + 1) + m3] + (j != i ? ci[j * (MM + 1) + m3] : 0);
            double dl = ov[i] + (j != i ? ov[j] : 0), f0 = F(T2, T3);
            if (in[i]) {   // remove the pair
                if (lost + dl > budget) continue;
                double f1 = F(T2 - d2, T3 - d3);
                if (f1 < f0 && rnd() >= exp((f1 - f0) / tau)) continue;
                del(i); if (j != i) del(j); lost += dl; T2 -= d2; T3 -= d3;
            } else {       // add the pair
                double f1 = F(T2 + d2, T3 + d3);
                if (f1 < f0 && rnd() >= exp((f1 - f0) / tau)) continue;
                if (!can_add(i, j)) continue;
                add(i); if (j != i) add(j); lost -= dl; T2 += d2; T3 += d3;
            }
            double f = F(T2, T3);
            if (f > bestf + 1e-13) {
                bestf = f; bestlost = lost; bestout = 0;
                for (int k = 0; k < nm; k++) if (ov[mem[k]] < (1.0 - 1e-9) / N) bestout++;
                double K = 1e9; for (int m = 1; m <= MM; m++) { double s = 0; for (int k = 0; k < nm; k++) s += ci[mem[k] * (MM + 1) + m]; if (s < K) K = s; }
                bestK = K;
            }
        }
    }
    const char *nm2[3] = {"min(T(%d),T(%d))", "T(%d) alone", "T(%d) alone"}; char lab[64];
    if (OBJ == 2) snprintf(lab, 64, nm2[2], m3); else snprintf(lab, 64, nm2[OBJ], m2, m3);
    printf("q %d N %d budget %.3f: %d restarts, %lld moves; best %s = %.7f (minus v* %+.2e), mu(S minus C) = %.5f, %d cells not inside S; min_{m<=64} T there = %.7f (minus v* %+.2e)\n",
           q, N, budget, restarts, moves, lab, bestf, bestf - vs, bestlost, bestout, bestK, bestK - vs);
    return 0;
}
