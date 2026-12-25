# The interval pairs R_a = ±(a, 2a) in the circle (sum-free for a <= 1/6, complete for a >= 1/8), and R* = R_a at a = 1/sqrt(60).
# Checks the closed forms used in the proof that min_m T_{R*}(m) = 5/6 - sqrt(15)/5, and scans the family for min T and S.
import math
def G(y):                       # antiderivative of 1 - 2||t||
    f = math.floor(y); u = y - f
    return f / 2 + (u - u * u if u <= 0.5 else u * u - u + 0.5)
def T(a, m): return 2 * (G(2 * m * a) - G(m * a)) / m
def lam(a, m): return (math.sin(4 * math.pi * m * a) - math.sin(2 * math.pi * m * a)) / (math.pi * m)
c1 = 0.4392836029; c0 = 1 - c1
# closed forms on 1/8 <= a <= 1/6
err = max(abs(T(a, 1) - (2*a - 6*a*a)) + abs(T(a, 2) - (20*a*a - 6*a + 0.5)) + abs(T(a, 3) - (30*a*a - 6*a + 1/3))
          for a in [1/8 + i * (1/6 - 1/8) / 1000 for i in range(1001)])
print('closed forms T(1) = 2a - 6a^2, T(2) = 20a^2 - 6a + 1/2, T(3) = 30a^2 - 6a + 1/3 on [1/8, 1/6]: max error %.1e' % err)
a = 1 / math.sqrt(60); v = 5 / 6 - math.sqrt(15) / 5
tail = a - 7 * 1.2020569031595942 / math.pi**3 / 4
print('R*: a = 1/sqrt60 = %.10f, mu = %.6f, T(1) = %.6f, T(2) = %.10f, T(3) = %.10f, 5/6 - sqrt15/5 = %.10f' % (a, 2*a, T(a, 1), T(a, 2), T(a, 3), v))
print('    tail bound: T(m) >= a - 7 zeta(3)/(pi^3 m) >= %.6f for m >= 4; direct min over 4 <= m < 10^5: %.6f' % (tail, min(T(a, m) for m in range(4, 100000))))
print('    S(R*) = %.5f' % (c0 * 2 * a + c1 * min(lam(a, m) for m in range(1, 20000))))
grid = [x / 200000 for x in range(2000, 33334)]
bt = max((min(T(x, m) for m in range(1, 60)), x) for x in grid)
bs = max((c0 * 2 * x + c1 * min(lam(x, m) for m in range(1, 400)), x) for x in grid)
print('scan of R_a, 0.01 <= a <= 1/6: max min T = %.6f at a = %.5f;  max S = %.5f at a = %.5f (mu = %.4f)' % (bt[0], bt[1], bs[0], bs[1], 2 * bs[1]))
print('middle third (a = 1/6): min T = %.6f = 1/18, S = %.5f' % (min(T(1/6, m) for m in range(1, 60)), c0 / 3 + c1 * min(lam(1/6, m) for m in range(1, 400))))
