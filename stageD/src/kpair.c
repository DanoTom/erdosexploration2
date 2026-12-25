// Certified branch and bound for Conjecture K on unions of K symmetric pairs of arcs (generalizes twopair.c):
//   R = ∪_i ±(a_i, b_i),  0 <= a_i, b_i <= 1/2  (pair i empty when b_i <= a_i),  a_1 <= a_2 <= ... <= a_K.
// Claim checked: every such sum-free R has min_m T_R(m) <= v* + EPS, v* = 5/6 - sqrt(15)/5. A box of endpoints is closed when
//   (i)  its inner set ∪ ±(hi a_i, lo b_i) is not sum-free (positive overlap with its own sumset), or
//   (ii) U = min( mu_out/2 , min_{m<=M} T_out(m) ) <= v* + EPS, where T_out, mu_out belong to the merged outer union ∪ ±(lo a_i, hi b_i)
//        (T is monotone under inclusion since 1-2||t|| >= 0; min_m T_R(m) <= mu(R)/2 for every R).
//   (iii) (only when Q >= 1; eighth part) mu(S_q(R*) minus inner set) <= RAD - 1e-12 for some q <= Q. By Corollary K1-local at S_q(R*)
//        (seventh part), with RAD = 0.004, every sum-free set of the box then has min(T(2q), T(3q)) <= v*, with equality only at S_q(R*).
//        Nothing is assumed about the rest of the box, so this closes the boxes near R* with a second pair that shrinks to nothing.
//   With TIGHT = 1 (eighth part), (ii) uses the outer union minus I + I, where I is the inner set: every sum-free R of the box contains I,
//   so R misses I + I. This removes at once short pairs that fall in I + I.
//   With CANON = 1 (eighth part) only canonical boxes are searched: exactly K nonempty, disjoint, ordered arcs a_1 < b_1 <= a_2 < ... < b_K.
//   Unions of fewer arcs are left to the runs with smaller K. This removes the redundant representations (a pair inside another one),
//   which make the set of extremal configurations high-dimensional: with K = 3, R* is reached on a 4-dimensional family otherwise.
// With EPS < 0 (rule (ii) then needs U < v*) and Q >= 1, and no box left unresolved, the claim is exact: min_m T <= v*, and a sum-free
// set of the class reaches v* only if it is S_q(R*) for some q <= Q.
// usage: kpair K EPS M slices id nproc [WMIN [Q [RAD [TIGHT [CANON [SD S0 s0]]]]]]   (slices of a_1; boxes narrower than WMIN, default 1e-9,
//        are reported as unresolved; Q = 0, RAD = 0.004, TIGHT = 0 and CANON = 0 by default). With SD >= 1 the slices are taken along
//        coordinate SD instead (1 = b_1, 2 = a_2, ...), and a_1 is restricted to slice s0 of S0, [0.5 s0/S0, 0.5 (s0+1)/S0]: this spreads
//        one hard slice of a_1 over several processes.
//   Options after the positional arguments (ninth part): fill=1 turns on rule (iv) below; r=d:j:n (repeatable) restricts coordinate d
//   (0 = a_1, 1 = b_1, 2 = a_2, ...) to [0.5 j/n, 0.5 (j+1)/n], so that a driver can split a hard job into exact pieces; stats=1 prints
//   how many boxes fall in each class (near some S_q(R*) or not, with a short gap or not, with a short arc or not).
//   box=l_0,...,l_{2K-1},h_0,...,h_{2K-1} starts from that box (needs slices = 1); budget=SECONDS stops the search after that much time
//   and prints every box still waiting on the stack as "BOX l_0,...,h_{2K-1}" with 17 significant digits (exact for doubles). The boxes
//   explored and the boxes printed partition the starting box exactly, so a driver can continue with them and lose no work.
//   (iv) (fill=1, needs CANON; ninth part) some gap J = (b_i, a_{i+1}) can be filled: with J_box = (lo b_i, hi a_{i+1}) and O the outer
//        union, J_box misses O + O, O misses J_box + J_box and J_box - J_box, and ±J_box is sum-free (all with a margin of 1e-12).
//        Then every R of the box is contained in R ∪ ±J, which is sum-free and has K - 1 arcs, and T is monotone. So rule (iv) is sound
//        GIVEN the claim for K - 1 arcs (Computation K6), and keeps the equality cases: if J has positive length, min T_R < v*.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define KMAX 6
static double EPS, VSTAR, WMIN = 1e-9, RAD = 0.004, AL; static int M, K, Q = 0, TIGHT = 0, CANON = 0, SD = 0, S0 = 1, s0 = 0, FILL = 0, STATS = 0;
static int NR = 0, RD[32], RJ[32], RN[32]; static double BUDGET = 0, BOX[4 * KMAX]; static int HAVEBOX = 0;   // restrictions r=d:j:n, coordinate d in [0.5 j/n, 0.5 (j+1)/n]
static double SQ[8][64][2]; static int NSQ[8];   // S_q(R*) ∩ (0, 1/2) as a list of intervals, q = 1..Q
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
static int mergeiv(double *a, double *b, int k) {   // sort intervals by left end and merge; returns the new count
    for (int i = 1; i < k; i++) for (int j = i; j > 0 && a[j] < a[j - 1]; j--) { double t = a[j]; a[j] = a[j - 1]; a[j - 1] = t; t = b[j]; b[j] = b[j - 1]; b[j - 1] = t; }
    int n = 0; for (int i = 0; i < k; i++) { if (n && a[i] <= b[n - 1]) { if (b[i] > b[n - 1]) b[n - 1] = b[i]; } else { a[n] = a[i]; b[n] = b[i]; n++; } }
    return n;
}
#define NIV 4096
static double upper(const double *lo, const double *hi) {
    double al[NIV], bl[NIV]; int k = 0;
    for (int i = 0; i < K; i++) { double x = lo[2 * i], y = hi[2 * i + 1]; if (y > x) { al[k] = x; bl[k] = y; k++; } }
    int n = mergeiv(al, bl, k);
    if (TIGHT) {   // remove (I + I) ∩ (0, 1/2) from the outer arcs; I = ∪ ±(hi a_i, lo b_i) is symmetric, so is I + I
        double ia[KMAX], ib[KMAX]; int ni = 0;
        for (int i = 0; i < K; i++) { double x = hi[2 * i], y = lo[2 * i + 1]; if (y > x) { ia[ni] = x; ib[ni] = y; ni++; } }
        static double sa[NIV], sb[NIV]; int ns = 0, full = 0;
        for (int i = 0; i < ni; i++) for (int j = 0; j < ni; j++) for (int t = 0; t < 2; t++) {
            double x = t ? ia[i] - ib[j] : ia[i] + ia[j], y = t ? ib[i] - ia[j] : ib[i] + ib[j];   // A_i + A_j and A_i - A_j
            for (int sg = 0; sg < 2; sg++) {   // the interval and its negative, folded into (0, 1/2)
                double u = sg ? -y : x, v = sg ? -x : y;
                for (int sh = -2; sh <= 2; sh++) { double l = u + sh > 0 ? u + sh : 0, h = v + sh < 0.5 ? v + sh : 0.5; if (h > l) { if (ns < NIV) { sa[ns] = l; sb[ns] = h; ns++; } else full = 1; } }
            }
        }
        if (full) ns = 0;   // never happens for K <= 4 (at most 16 * 2 * 2 * 2 pieces); dropping the sumset is always safe
        ns = mergeiv(sa, sb, ns);
        static double na[2 * NIV], nb[2 * NIV]; int nn = 0;   // outer minus sumset: at most n + ns pieces, so no overflow
        for (int i = 0; i < n; i++) { double cur = al[i];
            for (int j = 0; j < ns && cur < bl[i]; j++) { if (sb[j] <= cur) continue; if (sa[j] >= bl[i]) break;
                if (sa[j] > cur) { na[nn] = cur; nb[nn] = sa[j]; nn++; } cur = sb[j]; }
            if (cur < bl[i]) { na[nn] = cur; nb[nn] = bl[i]; nn++; } }
        if (nn <= NIV) { for (int i = 0; i < nn; i++) { al[i] = na[i]; bl[i] = nb[i]; } n = nn; }   // else keep the untightened outer (safe)
    }
    double mu = 0; for (int i = 0; i < n; i++) mu += 2 * (bl[i] - al[i]);
    double U = mu / 2;
    for (int m = 1; m <= M && U > VSTAR + EPS; m++) {
        double t = 0; for (int i = 0; i < n; i++) t += 2 * (G(m * bl[i]) - G(m * al[i])) / m;
        if (t < U) U = t;
    }
    return U;
}
static double lossof(const double *lo, const double *hi, int q, int outer) {   // mu(S_q(R*) minus the inner (or outer) set of the box
    double a[KMAX], b[KMAX]; int k = 0;
    for (int i = 0; i < K; i++) { double x = outer ? lo[2 * i] : hi[2 * i], y = outer ? hi[2 * i + 1] : lo[2 * i + 1]; if (y > x) { a[k] = x; b[k] = y; k++; } }
    for (int i = 1; i < k; i++) for (int j = i; j > 0 && a[j] < a[j - 1]; j--) { double t = a[j]; a[j] = a[j - 1]; a[j - 1] = t; t = b[j]; b[j] = b[j - 1]; b[j - 1] = t; }
    int n = 0; for (int i = 0; i < k; i++) { if (n && a[i] <= b[n - 1]) { if (b[i] > b[n - 1]) b[n - 1] = b[i]; } else { a[n] = a[i]; b[n] = b[i]; n++; } }
    double inside = 0;
    for (int s = 0; s < NSQ[q]; s++) for (int i = 0; i < n; i++) { double l = a[i] > SQ[q][s][0] ? a[i] : SQ[q][s][0], h = b[i] < SQ[q][s][1] ? b[i] : SQ[q][s][1]; if (h > l) inside += h - l; }
    return 2 * (AL - inside);   // S_q(R*) has measure 2 AL, half of it in (0, 1/2)
}
static double localloss(const double *lo, const double *hi, int q) { return lossof(lo, hi, q, 0); }
static int meets(double x, double y, double u, double v) {   // does (x - 1e-12, y + 1e-12) meet (u, v) or (-v, -u), modulo 1?
    return ov(x - 1e-12, y + 1e-12, u, v) + ov(x - 1e-12, y + 1e-12, -v, -u) > 0; }
static int fillable(const double *lo, const double *hi) {   // rule (iv): some gap J = (b_i, a_{i+1}) can be filled for every R of the box
    double oa[KMAX], ob[KMAX]; int n = 0;
    for (int i = 0; i < K; i++) { double x = lo[2 * i], y = hi[2 * i + 1]; if (y > x) { oa[n] = x; ob[n] = y; n++; } }
    n = mergeiv(oa, ob, n);
    for (int g = 0; g + 1 < K; g++) {
        double jl = lo[2 * g + 1], jh = hi[2 * g + 2];   // J ⊂ (lo b_g, hi a_{g+1}) for every R of the box
        if (jh <= jl) return 1;   // b_g = a_{g+1} throughout: R already has K - 1 arcs
        int ok = 1;
        for (int i = 0; i < n && ok; i++) for (int j = 0; j < n && ok; j++)   // J misses O + O (O symmetric: A_i + A_j, A_i - A_j, negatives)
            if (meets(oa[i] + oa[j], ob[i] + ob[j], jl, jh) || meets(oa[i] - ob[j], ob[i] - oa[j], jl, jh)) ok = 0;
        for (int i = 0; i < n && ok; i++)   // O misses J + J and J - J
            if (meets(2 * jl, 2 * jh, oa[i], ob[i]) || meets(jl - jh, jh - jl, oa[i], ob[i])) ok = 0;
        if (ok && (meets(2 * jl, 2 * jh, jl, jh) || meets(jl - jh, jh - jl, jl, jh))) ok = 0;   // ±J is sum-free
        if (ok) return 1;
    }
    return 0;
}
static long long cls[8];
static int evalbox(const double *lo, const double *hi, int *bestp, double *midp, double *Uout) {   // 0: split at *bestp; 1 bad order; 2 infeasible; 3 local; 4 filled; 5 bound; 6 unresolved
    int bad = 0; for (int i = 0; i + 1 < K; i++) if (lo[2 * i] > hi[2 * i + 2]) bad = 1;   // a_1 <= a_2 <= ...
    if (CANON) for (int i = 0; i < K; i++) {   // a_i < b_i, and b_i <= a_{i+1}
        if (hi[2 * i + 1] <= lo[2 * i]) bad = 1;
        if (i + 1 < K && lo[2 * i + 1] > hi[2 * i + 2]) bad = 1;
    }
    if (bad) return 1;
    double ia[KMAX], ib[KMAX]; for (int i = 0; i < K; i++) { ia[i] = hi[2 * i]; ib[i] = lo[2 * i + 1]; }
    if (STATS) {   // class: bit 0 near some S_q(R*) (outer set loses <= RAD of it), bit 1 a gap shorter than 0.01, bit 2 an arc shorter than 0.01
        int c = 0; for (int q = 1; q <= (Q > 0 ? Q : K); q++) if (lossof(lo, hi, q, 1) <= RAD) c |= 1;
        for (int i = 0; i + 1 < K; i++) if (hi[2 * i + 2] - lo[2 * i + 1] <= 0.01) c |= 2;
        for (int i = 0; i < K; i++) if (hi[2 * i + 1] - lo[2 * i] <= 0.01) c |= 4;
        cls[c]++;
    }
    if (notsumfree(ia, ib)) return 2;
    int loc = 0; for (int q = 1; q <= Q && !loc; q++) if (localloss(lo, hi, q) <= RAD - 1e-12) loc = 1;
    if (loc) return 3;
    if (FILL && fillable(lo, hi)) return 4;
    double U = upper(lo, hi); if (Uout) *Uout = U;
    if (U <= VSTAR + EPS) return 5;
    int best = -1; double w = 0;
    for (int i = 0; i < K; i++) {
        if (hi[2 * i + 1] <= lo[2 * i]) continue;
        for (int d = 2 * i; d < 2 * i + 2; d++) if (hi[d] - lo[d] > w) { w = hi[d] - lo[d]; best = d; }
    }
    if (best < 0 || w < WMIN) return 6;
    *bestp = best; *midp = 0.5 * (lo[best] + hi[best]);
    return 0;
}
int main(int argc, char **argv) {
    K = atoi(argv[1]); EPS = atof(argv[2]); M = atoi(argv[3]); int S = atoi(argv[4]), id = atoi(argv[5]), np = atoi(argv[6]); if (argc > 7) WMIN = atof(argv[7]); if (argc > 8) Q = atoi(argv[8]); if (argc > 9) RAD = atof(argv[9]); if (argc > 10) TIGHT = atoi(argv[10]); if (argc > 11) CANON = atoi(argv[11]);
    int pos = 12;
    if (argc > 14 && !strchr(argv[12], '=')) { SD = atoi(argv[12]); S0 = atoi(argv[13]); s0 = atoi(argv[14]); pos = 15; }
    for (int a = pos; a < argc; a++) {
        if (!strncmp(argv[a], "fill=", 5)) FILL = atoi(argv[a] + 5);
        else if (!strncmp(argv[a], "stats=", 6)) STATS = atoi(argv[a] + 6);
        else if (!strncmp(argv[a], "budget=", 7)) BUDGET = atof(argv[a] + 7);
        else if (!strncmp(argv[a], "box=", 4)) { char *p = argv[a] + 4; int c = 0;
            while (*p && c < 4 * KMAX) { BOX[c++] = strtod(p, &p); if (*p == ',') p++; else break; }
            HAVEBOX = c; }
        else if (!strncmp(argv[a], "r=", 2) && NR < 32 && sscanf(argv[a] + 2, "%d:%d:%d", &RD[NR], &RJ[NR], &RN[NR]) == 3) NR++;
        else { fprintf(stderr, "bad option %s\n", argv[a]); return 1; }
    }
    if (K < 1 || K > KMAX) return 1;
    if (HAVEBOX && HAVEBOX != 4 * K) { fprintf(stderr, "box= needs %d numbers\n", 4 * K); return 1; }
    if ((HAVEBOX || BUDGET > 0) && S != 1) { fprintf(stderr, "box= and budget= need slices = 1\n"); return 1; }
    if (FILL && !CANON) { fprintf(stderr, "fill=1 needs CANON = 1\n"); return 1; }
    for (int r = 0; r < NR; r++) if (RD[r] < 0 || RD[r] >= 2 * K || RN[r] < 1 || RJ[r] < 0 || RJ[r] >= RN[r]) { fprintf(stderr, "bad restriction\n"); return 1; }
    VSTAR = 5.0 / 6 - sqrt(15.0) / 5; AL = 1 / sqrt(60.0);
    if (Q > 7) return 1;
    for (int q = 1; q <= Q; q++) for (int k = 0; k < q; k++) {
        double I[2][2] = {{(AL + k) / q, (2 * AL + k) / q}, {(1 - 2 * AL + k) / q, (1 - AL + k) / q}};
        for (int s = 0; s < 2; s++) { double l = I[s][0], h = I[s][1] < 0.5 ? I[s][1] : 0.5; if (h > l) { SQ[q][NSQ[q]][0] = l; SQ[q][NSQ[q]][1] = h; NSQ[q]++; } }
    }
    int D = 2 * K; static double stk[20000][2 * 2 * KMAX];
    long long nodes = 0, infeas = 0, bound = 0, unres = 0, local = 0, filled = 0; int stopped = 0; clock_t tstart = clock(); double worstU = 0, wb[2 * 2 * KMAX] = {0};
    for (int s = id; s < S; s += np) {
        int sp = 0;
        for (int d = 0; d < D; d++) { stk[0][d] = 0; stk[0][D + d] = 0.5; }
        if (SD > 0) { stk[0][0] = 0.5 * s0 / S0; stk[0][D] = 0.5 * (s0 + 1) / S0; stk[0][SD] = 0.5 * s / S; stk[0][D + SD] = 0.5 * (s + 1) / S; }
        else { stk[0][0] = 0.5 * s / S; stk[0][D] = 0.5 * (s + 1) / S; }
        int empty = 0;
        for (int r = 0; r < NR; r++) { double l = 0.5 * RJ[r] / RN[r], h = 0.5 * (RJ[r] + 1) / RN[r]; int d = RD[r];
            if (l > stk[0][d]) stk[0][d] = l;
            if (h < stk[0][D + d]) stk[0][D + d] = h;
            if (stk[0][d] > stk[0][D + d]) empty = 1;
        }
        if (HAVEBOX) for (int d = 0; d < 2 * D; d++) stk[0][d] = BOX[d];
        if (empty) continue;
        sp = 1;
        while (sp) {
            if (BUDGET > 0 && (nodes & 65535) == 0 && (double)(clock() - tstart) / CLOCKS_PER_SEC > BUDGET) { stopped = sp; break; }
            sp--; double lo[2 * KMAX], hi[2 * KMAX]; for (int d = 0; d < D; d++) { lo[d] = stk[sp][d]; hi[d] = stk[sp][D + d]; }
            nodes++;
            int best; double mid, U;
            int r = evalbox(lo, hi, &best, &mid, &U);
            if (r == 1) continue;
            if (r == 2) { infeas++; continue; }
            if (r == 3) { local++; continue; }
            if (r == 4) { filled++; continue; }
            if (r == 5) { bound++; continue; }
            if (r == 6) { unres++; if (U > worstU) { worstU = U; for (int d = 0; d < D; d++) { wb[d] = lo[d]; wb[D + d] = hi[d]; } } continue; }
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
    if (SD > 0) printf(", slices along coordinate %d with a_1 in slice %d of %d", SD, s0, S0);
    if (Q > 0) printf(", closed local (q <= %d, radius %.4f) %lld", Q, RAD, local);
    if (TIGHT) printf(", outer minus I+I");
    if (CANON) printf(", canonical (exactly %d disjoint arcs)", K);
    if (FILL) printf(", closed by filling a gap %lld", filled);
    for (int r = 0; r < NR; r++) printf(", r=%d:%d:%d", RD[r], RJ[r], RN[r]);
    if (stopped) printf(", stopped by budget with %d boxes left", stopped);
    if (STATS) { printf(", classes (near, short gap, short arc)"); for (int c = 0; c < 8; c++) printf(" %d%d%d:%lld", c & 1, (c >> 1) & 1, (c >> 2) & 1, cls[c]); }
    if (unres) { printf(" (worst U - v* = %.3e at", worstU - VSTAR); for (int d = 0; d < D; d++) printf(" [%.5f,%.5f]", wb[d], wb[D + d]); printf(")"); }
    printf("\n");
    for (int t = 0; t < stopped; t++) { printf("BOX"); for (int d = 0; d < 2 * D; d++) printf("%c%.17g", d ? ',' : ' ', stk[t][d]); printf("\n"); }
    return 0;
}
