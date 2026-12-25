// All maximal symmetric sum-free D in Z_p with 1 in D (every D has a dilate containing 1; all quantities below are
// invariant under dilation). One line per set:  k |2D| complete lambda_min*p minT*p^2 energy lambda_max*p
//   k = |D|, |2D| = |D + D|, complete = (D ∪ 2D = Z_p), lambda_min = min over r != 0 of (1/p) sum_{x in D} cos(2 pi r x/p),
//   minT = min over r != 0 of (1/p) sum_{x in D} (1 - 2||rx/p||)  (printed times p^2, an integer),
//   energy = #{(a,b,c,e) in D^4 : a + b = c + e},  lambda_max = max over r != 0 of (1/p) sum_{x in D} cos(2 pi r x/p).
// usage: zpstats p      (p prime, 5 <= p <= 127)
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
int p, h;
vector<int> cls2;          // class of 2c
vector<vector<int>> spl;   // spl[a][b] = classes of a+b and a-b, as a bitmask
u64 sumMask[64][64];
long long cnt = 0;
inline int cl(int x) { x %= p; if (x < 0) x += p; return min(x, p - x); }

void leaf(u64 D) {
    // maximality: every class c outside D is blocked (c in D +- D, or 2c in D)
    u64 F = 0;
    for (int a = 1; a <= h; a++) if (D >> a & 1) for (int b = a; b <= h; b++) if (D >> b & 1) F |= sumMask[a][b];
    for (int c = 1; c <= h; c++) if (!(D >> c & 1) && !(F >> c & 1) && !(D >> cls2[c] & 1)) return;
    cnt++;
    vector<int> el;
    for (int c = 1; c <= h; c++) if (D >> c & 1) { el.push_back(c); el.push_back(p - c); }
    int k = el.size();
    vector<int> r(p, 0);
    for (int x : el) for (int y : el) r[(x + y) % p]++;
    int s2 = 0; long long E = 0; bool comp = true;
    vector<char> inD(p, 0); for (int x : el) inD[x] = 1;
    for (int x = 0; x < p; x++) { if (r[x]) s2++; E += (long long)r[x] * r[x]; if (!r[x] && !inD[x]) comp = false; }
    double lmin = 1e9, lmax = -1e9; long long tmin = LLONG_MAX;
    for (int a = 1; a <= h; a++) {
        double s = 0; long long t = 0;
        for (int c : el) { int y = (long long)a * c % p; s += cos(2 * M_PI * y / p); t += p - 2 * min(y, p - y); }
        lmin = min(lmin, s); lmax = max(lmax, s); tmin = min(tmin, t);
    }
    printf("%d %d %d %.6f %lld %lld %.6f\n", k, s2, comp ? 1 : 0, lmin, tmin, E, lmax);
}

void rec(int c, u64 D, u64 F) {
    if (c > h) { leaf(D); return; }
    bool ok = !(F >> c & 1) && !(D >> cls2[c] & 1);
    if (ok) {
        u64 D2 = D | (1ULL << c), F2 = F | sumMask[c][c];
        for (int a = 1; a <= h; a++) if (D >> a & 1) F2 |= sumMask[a][c];
        if (!(F2 & D2)) rec(c + 1, D2, F2);
    }
    rec(c + 1, D, F);
}

int main(int argc, char** argv) {
    p = atoi(argv[1]); h = (p - 1) / 2;
    if (h > 63) { fprintf(stderr, "p too large\n"); return 1; }
    cls2.assign(h + 1, 0);
    for (int c = 1; c <= h; c++) cls2[c] = cl(2 * c);
    for (int a = 1; a <= h; a++) for (int b = 1; b <= h; b++) {
        u64 m = 0; int s = cl(a + b), d = cl(a - b);
        if (s) m |= 1ULL << s; if (d) m |= 1ULL << d;
        sumMask[a][b] = m;
    }
    u64 D = 1ULL << 1, F = sumMask[1][1];
    rec(2, D, F);
    fprintf(stderr, "p=%d maximal sets with 1 in D: %lld\n", p, cnt);
}
