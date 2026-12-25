# Lemma Q with the true energy and the true lambda_max of each set: which sets does it prove Conjecture S for?
# Lemma Q is the whole consequence of d, sum lambda^2, sum lambda^3, sum lambda^4 and lambda_max (Bhatia-Davis), so a set it misses
# needs other information.  usage: python3 fourmoment.py DIR   (DIR holds the st_<p>.txt files written by zpstats)
import math, glob, os, sys
from collections import Counter
c1 = 0.4392836029; c0 = 1 - c1
rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[1], 'st_*.txt'))):
    p = int(os.path.basename(f)[3:-4])
    if p < 43: continue
    for line in open(f):
        k, s2, comp, lmin, tmin, E, lmax = line.split()
        k = int(k); comp = int(comp); E = int(E); d = k / p
        if d < 0.17: continue
        L = -float(lmin) / p; M = max(0.0, float(lmax) / p)
        a = E / p**3 - d**4                                   # sum over r != 0 of lambda^4
        F = (a + M * d**3) / (d**3 + M * d * (1 - d))          # Lemma Q with the true M
        need = (c0 - 0.08 / d) / c1 * d                        # L needed for S
        rows.append((p, k, d, comp, E / k**3, L, F, need))
print('maximal sets with p >= 43 and d >= 0.17: %d (complete: %d)' % (len(rows), sum(r[3] for r in rows)))
print('check, L >= F for every set: min L - F = %.6f' % min(r[5] - r[6] for r in rows))
for comp, name in ((0, 'incomplete'), (1, 'complete')):
    R = [r for r in rows if r[3] == comp]; miss = [r for r in R if r[6] < r[7]]
    print('%s: %d sets, Lemma Q (true E, true lambda_max) misses %d; min F - need = %.4f' % (name, len(R), len(miss), min(r[6] - r[7] for r in R)))
    if miss:
        print('  missed sets: d in %.3f..%.3f, true slack L - need >= %.4f' % (min(r[2] for r in miss), max(r[2] for r in miss), min(r[5] - r[7] for r in miss)))
        cnt = Counter(r[0] for r in miss); tot = Counter(r[0] for r in R)
        print('  by p (missed/complete): ' + ' '.join('%d:%d/%d' % (p, cnt[p], tot[p]) for p in sorted(tot)))
print('smallest E/|D|^3 by density bin (59 <= p <= 113): all sets / complete sets / d/(1-d)')
for lo, hi in [(0.17,0.19),(0.19,0.21),(0.21,0.23),(0.23,0.25),(0.25,0.27),(0.27,0.29),(0.29,0.31),(0.31,0.34)]:
    R = [r for r in rows if lo <= r[2] < hi and r[0] >= 59]
    print('  %.2f-%.2f: %.4f / %.4f / %.4f' % (lo, hi, min(r[4] for r in R), min(r[4] for r in R if r[3]), lo / (1 - lo)))
