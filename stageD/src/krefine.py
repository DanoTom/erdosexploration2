# Refine every dumped cell set continuously: its runs of cells become intervals, whose endpoints are optimized by Nelder-Mead
# on min_{m<=MM} T - W * overlap (sum-free violation), from several perturbed starts. Reports the best feasible values.
import numpy as np, sys
from scipy.optimize import minimize
# usage: python3 krefine.py N [FILE]   (reads FILE, default dump_N.txt, written by: ./torus_dump N 4 0.040 | grep '^D' > dump_N.txt)
N = int(sys.argv[1]); FN = sys.argv[2] if len(sys.argv) > 2 else 'dump_%d.txt' % N; MM = 200; W = 50.0; rng = np.random.default_rng(1)
ms = np.arange(1, MM + 1)
def G(y):
    f = np.floor(y); u = y - f
    return f / 2 + np.where(u <= 0.5, u - u * u, u * u - u + 0.5)
def Tv(a, b): return (2 * (G(np.outer(ms, b)) - G(np.outer(ms, a))) / ms[:, None]).sum(axis=1)
def ov(a1, b1, a2, b2):
    return sum(max(0.0, min(b1, b2 + n) - max(a1, a2 + n)) for n in (-2, -1, 0, 1, 2))
def overlap(a, b):
    I = [(x, y) for x, y in zip(a, b) if y - x > 1e-12]; tg = I + [(-y, -x) for x, y in I]; tot = 0.0
    for i in range(len(I)):
        for j in range(len(I)):
            c = [(I[i][0] - I[j][1], I[i][1] - I[j][0])] + ([(I[i][0] + I[j][0], I[i][1] + I[j][1])] if i <= j else [])
            for x, y in c:
                for u, v in tg: tot += ov(x, y, u, v)
    return tot
def obj(x):
    a, b = x[0::2], x[1::2]
    if np.any(np.diff(x) < 0) or x[0] < 0 or x[-1] > 0.5: return 1.0   # disjoint intervals, in order, inside (0, 1/2]
    return -(Tv(a, b).min() - W * overlap(a, b))
best = []
for line in open(FN):
    parts = line.split(); t0 = float(parts[1]); A = sorted(int(c) for c in parts[2:])
    runs = []; 
    for c in A:
        if runs and c == runs[-1][1] + 1: runs[-1][1] = c
        else: runs.append([c, c])
    x0 = np.array([v for r in runs for v in ((r[0] - 0.5) / N, min(0.5, (r[1] + 0.5) / N))])
    bx, bv = x0, obj(x0)
    for trial in range(3):
        st = bx + (rng.normal(0, 0.3 / N, size=len(x0)) if trial else 0)
        r = minimize(obj, st, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 6000, 'maxfev': 6000})
        if r.fun < bv: bx, bv = r.x, r.fun
    a, b = bx[0::2], bx[1::2]; T = Tv(a, b); o = overlap(a, b)
    assert np.all(np.diff(bx) >= 0) and bx[0] >= 0 and bx[-1] <= 0.5   # disjoint ordered intervals in (0, 1/2]
    best.append((T.min(), o, t0, len(runs), ' '.join('(%.5f,%.5f)' % (x, y) for x, y in zip(a, b))))
best.sort(reverse=True)
v = 5 / 6 - 15**0.5 / 5
print('N=%d: %d cell sets refined; best refined values (min T, overlap, cell value, #pairs, intervals):' % (N, len(best)))
for r in best[:6]: print('  %.6f  ov=%.1e  cells %.5f  %d pairs  %s' % r)
print('  refined sets with min T > 5/6 - sqrt15/5 + 1e-6 and overlap < 1e-9:', sum(1 for r in best if r[0] > v + 1e-6 and r[1] < 1e-9))
