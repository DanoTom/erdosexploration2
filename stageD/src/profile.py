# Summary of the files written by zpstats (one per prime, named st_<p>.txt, 7 columns:
#   k |D+D| complete p*lambda_min p^2*minT energy p*lambda_max).
# usage: python3 profile.py DIR [file with the exact maxima, e.g. ../results/zp_exact_max.txt]
# Prints, per prime: number of maximal sets, max of min T (and whether it matches the exact maximum),
# the best value of the one-harmonic bound S = c0 d + c1 lambda_min, and the same maxima restricted to incomplete sets
# (D ∪ (D+D) ≠ Z_p); then the smallest rho = -lambda_min/d per density bin; then checks of Lemma P and Lemma Q.
import sys, glob, math, re
c1 = 0.4392836029; c0 = 1 - c1
DIR = sys.argv[1]
exact = {}
if len(sys.argv) > 2:
    for l in open(sys.argv[2]):
        m = re.match(r'group (\d+) n=\d+ .*best (\d+)/(\d+)', l)
        if m: exact[int(m.group(1))] = int(m.group(2))
files = sorted(glob.glob(DIR + '/st_*.txt'), key=lambda f: int(re.search(r'st_(\d+)', f).group(1)))
data = {}
for f in files:
    p = int(re.search(r'st_(\d+)', f).group(1)); rows = []
    for l in open(f):
        k, s2, comp, lmin, t, E, lmax = l.split()
        rows.append((int(k), int(s2), int(comp), float(lmin), int(t), int(E), float(lmax)))
    data[p] = rows

print('  p    sets   max p^2*minT (exact)  complete?   max S  complete?  | incomplete: max minT, max S (d>=0.17)')
for p, rows in data.items():
    bt = max(rows, key=lambda r: r[4]); S = lambda r: c0 * r[0] / p + c1 * r[3] / p
    bs = max(rows, key=S)
    inc = [r for r in rows if r[2] == 0]
    it = max([r[4] for r in inc] or [0]) / p / p
    isv = max([S(r) for r in inc if r[0] >= 0.17 * p] or [0])
    ok = '' if p not in exact else ('= exact' if exact[p] == bt[4] else '!= exact %d' % exact[p])
    print(f'{p:4d} {len(rows):7d}   {bt[4]:6d} {ok:10s}      {bt[2]}      {S(bs):.4f}     {bs[2]}     |  {it:.4f}  {isv:.4f}')

bins = [(0.17, 0.19), (0.19, 0.21), (0.21, 0.23), (0.23, 0.25), (0.25, 0.27), (0.27, 0.29), (0.29, 0.31), (0.31, 0.34)]
print('\nsmallest rho = -lambda_min/d over maximal sets, by density bin')
print('   p ' + ' '.join(f'{a:.2f}-{b:.2f}' for a, b in bins))
for p, rows in data.items():
    if p < 59: continue
    mn = [min([-r[3] / r[0] for r in rows if a <= r[0] / p < b] or [9]) for a, b in bins]
    print(f'{p:4d} ' + ' '.join(f'  {x:.3f}  ' if x < 9 else '     -   ' for x in mn))
print('req a' + ' '.join(f'  {(c0 - 0.08 / a) / c1:.3f}  ' for a, b in bins), '  (rho needed by S at the bottom of the bin)')
print('req b' + ' '.join(f'  {(c0 - 0.08 / b) / c1:.3f}  ' for a, b in bins), '  (rho needed by S at the top of the bin)')
print('E1   ' + ' '.join(f'  {a / (1 - a):.3f}  ' for a, b in bins), '  (d/(1-d) at the bottom of the bin)')

n = nP = nQ = 0; ratio = 0; slack = 9
for p, rows in data.items():
    for k, s2, comp, lmin, t, E, lmax in rows:
        n += 1; d = k / p
        bP = math.sin(2 * math.pi * k / p) / math.sin(2 * math.pi / p)
        if lmax > bP + 1e-6: nP += 1
        ratio = max(ratio, lmax / bP)
        M0 = bP / p; a = d ** 3 / (s2 / k) - d ** 4
        F = (a + M0 * d ** 3) / (d ** 3 + M0 * d * (1 - d)); Lb = max(d * d / (1 - d), F)
        if -lmin / p < Lb - 1e-9: nQ += 1
        slack = min(slack, -lmin / p - Lb)
print(f'\n{n} sets. Lemma P (p*lambda_max <= sin(2 pi k/p)/sin(2 pi/p)): {nP} violations, largest ratio {ratio:.6f}.')
print(f'Lemma Q (-lambda_min >= max(d^2/(1-d), F(M0))): {nQ} violations, smallest slack {slack:.5f}.')
