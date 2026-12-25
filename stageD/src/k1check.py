# Theorem K1 check: every symmetric sum-free interval pair ±(a, b), 0 < a < b <= 1/2, has min_m T <= v* = 5/6 - sqrt(15)/5,
# with equality only at (a, b) = (1/sqrt60, 2/sqrt60). Brute force on a grid, against the case analysis of the proof.
import math
def G(y):
    f = math.floor(y); u = y - f
    return f / 2 + (u - u * u if u <= 0.5 else u * u - u + 0.5)
def T(a, b, m): return 2 * (G(m * b) - G(m * a)) / m
v = 5 / 6 - math.sqrt(15) / 5
def sumfree(a, b): return a >= 1/3 or (b <= 2 * a and b <= 1/3)
n = 1200; worst = (-1, 0, 0); cnt = 0
for i in range(1, n):
    for j in range(i + 1, n + 1):
        a, b = i / (2 * n), j / (2 * n)
        if not sumfree(a, b): continue
        cnt += 1
        t = min(T(a, b, m) for m in range(1, 400))
        if t > worst[0]: worst = (t, a, b)
print('sum-free pairs on the grid: %d; largest min_{m<400} T = %.6f at (%.5f, %.5f); v* = %.6f' % (cnt, worst[0], worst[1], worst[2], v))
# the dilation step: for a < 1/12 the proof uses j with j*a in [1/12, 1/6]; check the bound T(jm) <= T_{R_{ja}}(m) numerically
bad = 0
for i in range(1, 2000):
    a = i / 2000 * (1/12)
    j = next(j for j in range(1, 10**6) if 1/12 <= j * a <= 1/6)
    g = j * a; m = 3 if g <= 1/8 else (2 if g >= 1 / math.sqrt(60) else 3)
    lhs = T(a, 2 * a, j * m); rhs = T(g, 2 * g, m)
    if lhs > rhs + 1e-12 or rhs > v + 1e-12: bad += 1
print('dilation step, 2000 values of a < 1/12: violations', bad)
