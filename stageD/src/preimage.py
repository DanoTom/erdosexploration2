# Lemma K0(c) check: for S_q = {x : qx in R}, T_{S_q}(m) = mu/2 + (g/q)^2 (T_R(m/g) - mu/2) if q/g is odd and mu/2 if q/g is even
# (g = gcd(m, q)); in particular T_{S_q}(m) = T_R(m/q) when q | m and min_m T_{S_q} = min_m T_R. Tested on R*, by direct integration over S_q.
import math
def G(y):
    f = math.floor(y); u = y - f
    return f / 2 + (u - u * u if u <= 0.5 else u * u - u + 0.5)
al = 1 / math.sqrt(60); R = [(al, 2 * al), (1 - 2 * al, 1 - al)]          # R* as arcs in [0, 1)
mu = 2 * al; v = 5 / 6 - math.sqrt(15) / 5
def T(arcs, m): return sum((G(m * b) - G(m * a)) / m for a, b in arcs)
def pre(arcs, q): return [((a + k) / q, (b + k) / q) for a, b in arcs for k in range(q)]
err = 0; mins = []
for q in range(1, 13):
    S = pre(R, q)
    for m in range(1, 200):
        g = math.gcd(m, q); r = q // g
        pred = mu / 2 if r % 2 == 0 else mu / 2 + (g / q) ** 2 * (T(R, m // g) - mu / 2)
        err = max(err, abs(T(S, m) - pred))
    mins.append((q, len(S) // 2, min(T(S, m) for m in range(1, 60 * q)), min(T(S, m) for m in range(1, q))) if q > 1 else (q, 1, min(T(S, m) for m in range(1, 60)), float('nan')))
print('max |T_{S_q}(m) - formula| over q <= 12, m < 200: %.2e' % err)
for q, k, t, tsmall in mins: print('q = %2d: %2d pairs of arcs, min_m T = %.9f (v* = %.9f), min over m < q = %.4f' % (q, k, t, v, tsmall))
