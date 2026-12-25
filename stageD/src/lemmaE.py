# Lemma E and Corollary E1 of ANGULAR.md: constants and a brute-force check.
#  1. the optimal constant c1* (cosine tangent to the tent 1 - 2||t||) and the margin of the rounded c1 = 0.4392;
#  2. the density range where Corollary E1 gives Conjecture C;
#  3. brute force: every symmetric sum-free D in some small groups satisfies
#       min_chi T(chi) <= c0 d + c1 lambda_min <= d (1 - c1/(1-d)).
# Runs in a few seconds with plain Python.
import math, itertools

lo, hi = math.pi / 2 + 1e-12, math.pi - 1e-12
f = lambda x: 1 - math.cos(x) - x * math.sin(x)      # tangency condition at phi = 2 pi t0
for _ in range(200):
    mid = (lo + hi) / 2
    lo, hi = (lo, mid) if f(lo) * f(mid) <= 0 else (mid, hi)
phi = (lo + hi) / 2
c1s = 1 / (math.pi * math.sin(phi))
print(f"optimal c1* = {c1s:.10f}, touching point t0 = {phi / (2 * math.pi):.6f}")

c1 = 0.4392
c0 = 1 - c1
g = lambda t: 2 * t - c1 * (1 - math.cos(2 * math.pi * t))
t0 = (math.pi - math.asin(1 / (math.pi * c1))) / (2 * math.pi)
print(f"c1 = {c1}: g(1/4) = {g(0.25):.6f}, critical point t0 = {t0:.6f}, g(t0) = {g(t0):.6f} (must be > 0)")
assert g(0.25) > 0 and g(t0) > 0
grid = min(g(0.25 + i / 100000) for i in range(25001))
print(f"min of g on a grid of [1/4, 1/2]: {grid:.6f} (g(0) = 0 is the only zero)")

b = 27 / 25 - c1
r1, r2 = (b - math.sqrt(b * b - 8 / 25)) / 2, (b + math.sqrt(b * b - 8 / 25)) / 2
print(f"Corollary E1 gives Conjecture C for d <= {r1:.5f} and for d >= {r2:.4f}; at d = 1/3 it gives {(1/3) * (1 - c1 / (2/3)):.4f}")


def check(mods):
    els = list(itertools.product(*[range(m) for m in mods]))
    n = len(els)
    add = lambda x, y: tuple((a + b) % m for a, b, m in zip(x, y, mods))
    neg = lambda x: tuple((-a) % m for a, m in zip(x, mods))
    zero = tuple(0 for _ in mods)
    classes, seen = [], set()
    for x in els:
        if x != zero and x not in seen:
            cl = {x, neg(x)}
            seen |= cl
            classes.append(sorted(cl))
    chars = [r for r in els if r != zero]
    ph = lambda r, x: sum(a * b / m for a, b, m in zip(r, x, mods)) % 1.0
    tent = {(r, x): 1 - 2 * min(ph(r, x), 1 - ph(r, x)) for r in chars for x in els}
    cosv = {(r, x): math.cos(2 * math.pi * ph(r, x)) for r in chars for x in els}
    worst, count = -1.0, 0

    def rec(i, D):
        nonlocal worst, count
        if i == len(classes):
            if not D:
                return
            count += 1
            d = len(D) / n
            T = min(sum(tent[(r, x)] for x in D) / n for r in chars)
            lam = min(sum(cosv[(r, x)] for x in D) / n for r in chars)
            mid, right = c0 * d + c1 * lam, d * (1 - c1 / (1 - d))
            assert T <= mid + 1e-12 and mid <= right + 1e-12, (mods, sorted(D))
            worst = max(worst, mid - right)
            return
        rec(i + 1, D)
        cl = classes[i]
        E = D | set(cl)
        if all(add(x, y) not in E for x in E for y in E):
            rec(i + 1, E)

    rec(0, frozenset())
    return n, count, worst


for mods in [(p,) for p in (5, 7, 11, 13, 17, 19, 23, 29, 31)] + [(2, 2, 2, 2), (4, 4), (2, 6), (2, 10), (5, 5), (3, 5)]:
    n, count, worst = check(mods)
    print(f"Z{mods}: {count} symmetric sum-free sets, inequality holds; max of (c0 d + c1 lambda_min) - d(1 - c1/(1-d)) = {worst:.4f}")

# Limit of the spectral identities alone. A pseudo-spectrum: lambda = d at the trivial character,
# -L at N characters, +u at their doubles, 0 elsewhere. It satisfies Parseval, the cubic identity and
# sum_{chi != 1} lambda(chi) lambda(2 chi) = -d^2, and its most negative value is -L.
for d in (0.2, 0.25):
    k = (1 - d) / d
    r = (k + math.sqrt(k * k - 4)) / 2          # r = L/u
    L = d / (r - 1 / r ** 2)
    u, N = L / r, d * d / (L * (L / r))
    errs = (N * (L * L + u * u) - (d - d * d), N * (u ** 3 - L ** 3) + d ** 3, N * L * u - d * d)
    assert max(abs(e) for e in errs) < 1e-12
    print(f"d = {d}: identities hold with rho = L/d = {L / d:.4f}; Conjecture S at this d needs rho >= {(c0 - 0.08 / d) / c1:.3f}")
