# Checks for the stable version of Theorem K1 (sixth part). al = 1/sqrt(60), v* = 5/6 - sqrt(15)/5.
# usage: python3 kstab.py   (about a minute)
import math, numpy as np
al = 1 / math.sqrt(60); v = 5 / 6 - math.sqrt(15) / 5
def G(y):
    f = math.floor(y); u = y - f
    return f / 2 + (u - u * u if u <= 0.5 else u * u - u + 0.5)
def T(arcs, m): return sum(2 * (G(m * b) - G(m * a)) / m for a, b in arcs)   # arcs in (0, 1/2), set = ±arcs
# (a) ratio condition of Theorem K1+: (2 - 12c - 8l)(30s - 6) - (18c - 2 + 12l)(6 - 20s) >= 0, s = al + c, for 1/8 < c < al, 0 <= l <= 0.02
worst = min(((2 - 12 * c - 8 * l) * (30 * (al + c) - 6) - (18 * c - 2 + 12 * l) * (6 - 20 * (al + c)), c, l)
            for c in np.linspace(0.125, al, 401) for l in np.linspace(0, 0.02, 41))
print('(a) ratio condition: smallest value %.5f at c = %.5f, lambda = %.4f (must be > 0)' % worst)
lmax = min(((2 - 12 * c) * (30 * (al + c) - 6) - (18 * c - 2) * (6 - 20 * (al + c))) / (8 * (30 * (al + c) - 6) + 12 * (6 - 20 * (al + c))) for c in np.linspace(0.125, al, 401))
print('    the condition holds for lambda up to %.5f, uniformly in c' % lmax)
# (b) representation function r = 1_{R*} * 1_{R*} on [0, 1/2] outside R*, against the formula used in the localization lemma
N = 200000; x = (np.arange(N) + 0.5) / N
ind = (((x > al) & (x < 2 * al)) | ((x > 1 - 2 * al) & (x < 1 - al))).astype(float)
r = np.real(np.fft.ifft(np.fft.fft(ind) ** 2)) / N
xs = (np.arange(N) + 1) / N    # circular convolution value at index k corresponds to x = (k+1)/N for cell centres (k1+k2+1)/N
def rform(t):
    if t <= al: return 2 * (al - t)
    if t < 2 * al: return None
    if t <= 3 * al: return t - 2 * al
    if t <= 1 - 4 * al: return 4 * al - t
    return 8 * al - 1
err = max(abs(r[k] - rform(xs[k])) for k in range(0, N // 2 - 1, 7) if rform(xs[k]) is not None)
print('(b) r(x) against the piecewise formula on [0, 1/2] minus R*: max error %.1e (grid 1/%d); 8*al - 1 = %.5f' % (err, N, 8 * al - 1))
# (c) near-extremal pairs: for sum-free ±(a, b) with min_m T >= v* - eta, check mu(R* \ R0) <= 20 eta (Lemma K1-near)
def sumfree(a, b): return a >= 1/3 or (b <= 2 * a and b <= 1/3)
ratio = 0; best = None; cnt = 0
for a in np.linspace(al - 0.004, al + 0.01, 561):
    for b in np.linspace(2 * al - 0.03, 2 * al + 0.004, 341):
        if not sumfree(a, b) or b <= a: continue
        t = min(T([(a, b)], m) for m in range(1, 120))
        eta = v - t
        if eta <= 1e-6 or eta > 0.003: continue
        cnt += 1
        lost = 2 * (max(0.0, a - al) + max(0.0, 2 * al - b))
        if lost / eta > ratio: ratio = lost / eta; best = (a, b, eta)
print('(c) %d sum-free pairs with 1e-6 < v* - min T <= 0.003: largest mu(R* minus R0)/(v* - min T) = %.2f at a = %.5f, b = %.5f, eta = %.2e (bound used: 20)' % ((cnt, ratio) + best))
