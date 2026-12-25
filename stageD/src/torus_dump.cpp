// Same as torus.cpp, plus a third argument: print every maximal cell set whose min T is at least that value, as "D minT c1 c2 ...".
// usage: torus_dump N mmax_factor threshold   (used by krefine.py)
// Sum-free open sets in the circle T = R/Z made of cells. For odd N, cell c is the open interval ((c-1/2)/N, (c+1/2)/N).
// A symmetric union of cells R = union over c in ±A is sum-free in T iff A ∩ (A + A + {-1,0,1}) = ∅ in Z_N.
// Enumerates every maximal such A (as classes c = min(x, N-x)) and reports, over all of them,
//   the largest min_{m>=1} T_R(m), T_R(m) = ∫_R (1 - 2||m y||) dy, and the largest S_R = c0 mu(R) + c1 min_{m>=1} ∫_R cos(2 pi m y) dy,
//   overall, among sets with mu(R) >= 0.17, and by density bin.  Characters m = 1..4N (mmax_factor N).
// Masks are 128-bit, so N <= 255.  usage: torus N [mmax_factor]
#include <bits/stdc++.h>
using namespace std;
typedef unsigned __int128 u64;
int N, h, MM;
u64 pairMask[128][128], twoMask[128];
static inline int ctz128(u64 B) { unsigned long long lo = (unsigned long long)B; return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((unsigned long long)(B >> 64)); }
vector<vector<double>> Tc, Lc;
long long leaves = 0;
const double c1 = 0.4392836029, c0 = 1 - c1;
struct Best { double v = -1; u64 A = 0; int m = 0; double mu = 0; } bT, bS, bT17, bS17, binT[8], binS[8];
const double edges[9] = {0.17,0.19,0.21,0.23,0.25,0.27,0.29,0.31,0.34};
int cls(long long x) { x %= N; if (x < 0) x += N; return min<long long>(x, N - x); }
double G(double y) { double f = floor(y), u = y - f; return f / 2 + (u <= 0.5 ? u - u * u : u * u - u + 0.5); }
double DUMP = -1;
void leaf(u64 A) {
    leaves++;
    int k = (__builtin_popcountll((unsigned long long)A) + __builtin_popcountll((unsigned long long)(A >> 64))); double mu = 2.0 * k / N;
    double tmin = 1e9, lmin = 1e9; int tm = 0;
    for (int m = 1; m <= MM; m++) {
        double t = 0, l = 0;
        for (u64 B = A; B; B &= B - 1) { int c = ctz128(B); t += Tc[m][c]; l += Lc[m][c]; }
        if (t < tmin) { tmin = t; tm = m; }
        lmin = min(lmin, l);
    }
    double S = c0 * mu + c1 * lmin;
    if (DUMP > 0 && tmin >= DUMP) { printf("D %.6f", tmin); for (int c = 1; c <= h; c++) if (A >> c & 1) printf(" %d", c); printf("\n"); }
    auto upd = [&](Best &b, double v) { if (v > b.v) { b.v = v; b.A = A; b.m = tm; b.mu = mu; } };
    upd(bT, tmin); upd(bS, S);
    if (mu >= 0.17) { upd(bT17, tmin); upd(bS17, S); }
    for (int i = 0; i < 8; i++) if (mu >= edges[i] && mu < edges[i+1]) { upd(binT[i], tmin); upd(binS[i], S); }
}
bool canAdd(int c, u64 A, u64 F) { return c != 1 && !(F >> c & 1) && !(twoMask[c] & (A | ((u64)1 << c))); }
void rec(int c, u64 A, u64 F) {
    if (c > h) {
        for (int x = 2; x <= h; x++) if (!(A >> x & 1) && canAdd(x, A, F)) return;   // not maximal
        leaf(A); return;
    }
    if (canAdd(c, A, F)) {
        u64 A2 = A | ((u64)1 << c), F2 = F | pairMask[c][c];
        for (u64 B = A; B; B &= B - 1) F2 |= pairMask[ctz128(B)][c];
        if (!(F2 & A2)) rec(c + 1, A2, F2);
    }
    rec(c + 1, A, F);
}
string show(u64 A) { string s; for (int c = 1; c <= h; c++) if (A >> c & 1) s += to_string(c) + " "; return s; }
int main(int argc, char **argv) {
    N = atoi(argv[1]); h = (N - 1) / 2; MM = (argc > 2 ? atoi(argv[2]) : 4) * N; if (argc > 3) DUMP = atof(argv[3]);
    for (int a = 1; a <= h; a++) {
        twoMask[a] = 0; for (int t = -1; t <= 1; t++) twoMask[a] |= (u64)1 << cls(2 * a + t);
        for (int b = 1; b <= h; b++) { u64 m = 0; for (int t = -1; t <= 1; t++) { m |= (u64)1 << cls(a + b + t); m |= (u64)1 << cls(a - b + t); } pairMask[a][b] = m & ~(u64)1; }
    }
    Tc.assign(MM + 1, vector<double>(h + 1)); Lc.assign(MM + 1, vector<double>(h + 1));
    for (int m = 1; m <= MM; m++) for (int c = 1; c <= h; c++) {
        double a = (c - 0.5) / N, b = (c + 0.5) / N;
        Tc[m][c] = 2 * (G(m * b) - G(m * a)) / m;                       // cells c and -c
        Lc[m][c] = 2 * cos(2 * M_PI * m * c / N) * sin(M_PI * m / N) / (M_PI * m);
    }
    rec(1, 0, 0);
    printf("N=%d maximal sets %lld\n", N, leaves);
    auto pr = [&](const char *name, Best &b) { printf("  %-22s %.6f  mu=%.4f argmin m=%d  A={%s}\n", name, b.v, b.mu, b.m, show(b.A).c_str()); };
    pr("max min T", bT); pr("max S", bS); pr("max min T (mu>=0.17)", bT17); pr("max S (mu>=0.17)", bS17);
    for (int i = 0; i < 8; i++) if (binS[i].v > -1) printf("  bin %.2f-%.2f: max S %.5f (mu=%.4f, A={%s})  max min T %.5f (A={%s})\n", edges[i], edges[i+1], binS[i].v, binS[i].mu, show(binS[i].A).c_str(), binT[i].v, show(binT[i].A).c_str());
}
