#!/usr/bin/env python3
"""
weighted_beta.py -- pilot for Erdos Problem #128 (weighted blow-ups).

For a finite graph F and a weight vector w (w_v >= 0, sum w_v = 1) define

    beta(F, w) = min { sum_{uv in E(F)} f_u f_v :
                       0 <= f_v <= w_v,  sum_v f_v = 1/2 }.

If H is a blow-up of F with class sizes s_v (n = sum s_v) then, with
w = s/n, H has floor(n/2) vertices spanning at most n^2 * beta(F, w) edges
(see RESEARCH.md, Lemma P1 and Lemma P2).  The conjecture of Erdos Problem
#128 is equivalent, up to the rounding discussed there, to
beta(F, w) <= 1/50 for all triangle-free F and all w.

Pipage reduction (RESEARCH.md, Lemma P1): the minimum is attained at an f
with at most one coordinate strictly between 0 and w_v, so

    beta(F, w) = min over (T, p) of  e_w(T) + (1/2 - w(T)) * d_w(p, T),

where T ranges over vertex sets with w(T) <= 1/2, p over vertices outside T
with w(T) + w_p >= 1/2, e_w(T) = sum_{uv in E, u,v in T} w_u w_v and
d_w(p, T) = sum_{u in T, up in E} w_u.  (T with w(T) = 1/2 needs no p.)

This script evaluates beta EXACTLY (fractions.Fraction) and, as a separate
NUMERICAL experiment only, searches for weights with large beta.

Usage:  python3 weighted_beta.py [--seed S] [--restarts R]
"""
import argparse
import itertools
import random
from fractions import Fraction as Fr


# ----------------------------------------------------------------- graphs
def cycle(n):
    return n, {(i, (i + 1) % n) if i < (i + 1) % n else ((i + 1) % n, i) for i in range(n)}


def petersen():
    # Kneser graph K(5,2): 2-subsets of {0..4}, adjacent iff disjoint.
    vs = list(itertools.combinations(range(5), 2))
    idx = {v: i for i, v in enumerate(vs)}
    E = {(idx[a], idx[b]) for a, b in itertools.combinations(vs, 2) if not set(a) & set(b)}
    return len(vs), E


def clebsch():
    # Folded 5-cube: vertices F_2^4, x ~ y iff x^y has weight 1 or 4.
    E = set()
    for x in range(16):
        for y in range(x + 1, 16):
            if bin(x ^ y).count("1") in (1, 4):
                E.add((x, y))
    return 16, E


def andrasfai(i):
    """Andrasfai graph Gamma_i as defined in Bispo-Mendonca-Mota,
    arXiv:2612.17292, Section 2: R={r0..r_{i-1}}, B={b0..b_{i-1}},
    G={g0..g_{i-2}}; r_j b_k iff j<=k; b_k g_l iff k<=l; g_l r_j iff l<j."""
    names = [("r", j) for j in range(i)] + [("b", j) for j in range(i)] + [("g", j) for j in range(i - 1)]
    idx = {v: t for t, v in enumerate(names)}
    E = set()
    for j in range(i):
        for k in range(i):
            if j <= k:
                E.add(tuple(sorted((idx[("r", j)], idx[("b", k)]))))
    for k in range(i):
        for l in range(i - 1):
            if k <= l:
                E.add(tuple(sorted((idx[("b", k)], idx[("g", l)]))))
    for l in range(i - 1):
        for j in range(i):
            if l < j:
                E.add(tuple(sorted((idx[("g", l)], idx[("r", j)]))))
    return names, idx, E


def vega(i):
    """Vega graph Upsilon_i (BMM, Section 2): Gamma_i plus x_c, y_c joined to
    every vertex of colour class c (c in r,b,g); x_c y_d for c != d (a
    six-cycle); two adjacent vertices x, y with x ~ x_r,x_b,x_g and
    y ~ y_r,y_b,y_g."""
    names, idx, E = andrasfai(i)
    names = list(names)
    for c in "rbg":
        for t in ("x", "y"):
            idx[(t, c)] = len(names); names.append((t, c))
    for t in ("x", "y"):
        idx[(t, "")] = len(names); names.append((t, ""))
    E = set(E)
    for c in "rbg":
        for v in names:
            if v[0] == c:
                for t in ("x", "y"):
                    E.add(tuple(sorted((idx[(t, c)], idx[v]))))
    for c in "rbg":
        for d in "rbg":
            if c != d:
                E.add(tuple(sorted((idx[("x", c)], idx[("y", d)]))))
    E.add(tuple(sorted((idx[("x", "")], idx[("y", "")]))))
    for c in "rbg":
        E.add(tuple(sorted((idx[("x", "")], idx[("x", c)]))))
        E.add(tuple(sorted((idx[("y", "")], idx[("y", c)]))))
    return len(names), E


def is_triangle_free(n, E):
    adj = [set() for _ in range(n)]
    for u, v in E:
        adj[u].add(v); adj[v].add(u)
    return all(not (adj[u] & adj[v]) for u, v in E)


# ------------------------------------------------------------ exact beta
def beta_exact(n, E, w, half=Fr(1, 2)):
    """Exact beta(F, w) by the pipage formula; w is a list of Fractions."""
    adj = [[] for _ in range(n)]
    for u, v in E:
        adj[u].append(v); adj[v].append(u)
    best = None
    for mask in range(1 << n):
        wT = sum((w[v] for v in range(n) if mask >> v & 1), Fr(0))
        if wT > half:
            continue
        eT = sum((w[u] * w[v] for u, v in E if (mask >> u & 1) and (mask >> v & 1)), Fr(0))
        rest = half - wT
        if rest == 0:
            cand = eT
            best = cand if best is None or cand < best else best
            continue
        for p in range(n):
            if mask >> p & 1 or w[p] < rest:
                continue
            d = sum((w[u] for u in adj[p] if mask >> u & 1), Fr(0))
            cand = eT + rest * d
            if best is None or cand < best:
                best = cand
    return best


_CACHE = {}


def _tables(n, E):
    key = (n, tuple(sorted(E)))
    if key not in _CACHE:
        import numpy as np
        M = ((np.arange(1 << n)[:, None] >> np.arange(n)[None, :]) & 1).astype(float)
        EU = np.array([u for u, v in E]); EV = np.array([v for u, v in E])
        A = np.zeros((n, n))
        A[EU, EV] = 1; A[EV, EU] = 1
        _CACHE[key] = (M, EU, EV, A, M[:, EU] * M[:, EV])
    return _CACHE[key]


def beta_float(n, E, w):
    """Same pipage formula in floating point (numpy, vectorised over all T).
    Used ONLY to guide the numerical search; never as evidence of a bound."""
    import numpy as np
    M, EU, EV, A, ME = _tables(n, E)
    w = np.asarray(w, dtype=float)
    wT = M @ w
    eT = ME @ (w[EU] * w[EV])
    rest = 0.5 - wT
    D = (M * w) @ A                      # D[T, p] = w-degree of p into T
    feas = (M == 0) & (w[None, :] >= rest[:, None]) & (rest[:, None] >= 0)
    cand = np.where(feas, eT[:, None] + rest[:, None] * D, np.inf)
    exact_half = np.where(np.abs(rest) <= 1e-15, eT, np.inf)
    return float(min(cand.min(), exact_half.min()))


def brute_blowup(n, E, sizes):
    """Independent check: build the blow-up with the given integer class
    sizes and compute min e(S) over all |S| = floor(N/2) by brute force."""
    verts = [c for c in range(n) for _ in range(sizes[c])]
    N = len(verts)
    Eset = set(E)
    best = None
    for S in itertools.combinations(range(N), N // 2):
        e = 0
        for a, b in itertools.combinations(S, 2):
            ca, cb = verts[a], verts[b]
            if (min(ca, cb), max(ca, cb)) in Eset:
                e += 1
        if best is None or e < best:
            best = e
            if e == 0:
                break
    return best, N


# ------------------------------------------------------------ search
def local_search(n, E, rng, iters=1500):
    w = [rng.random() for _ in range(n)]
    s = sum(w); w = [x / s for x in w]
    cur = beta_float(n, E, w)
    step = 0.2
    for _ in range(iters):
        i, j = rng.randrange(n), rng.randrange(n)
        if i == j:
            continue
        t = rng.uniform(-step, step) * max(w[i], w[j], 1e-3)
        wi, wj = w[i] + t, w[j] - t
        if wi < 0 or wj < 0:
            continue
        w2 = list(w); w2[i], w2[j] = wi, wj
        b = beta_float(n, E, w2)
        if b >= cur:
            w, cur = w2, b
        else:
            step *= 0.999
    return cur, w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=128)
    ap.add_argument("--restarts", type=int, default=6)
    ap.add_argument("--iters", type=int, default=1200)
    args = ap.parse_args()
    rng = random.Random(args.seed)

    graphs = {
        "C5": cycle(5),
        "Petersen": petersen(),
        "Clebsch": clebsch(),
        "Andrasfai_3": (lambda t: (len(t[0]), t[2]))(andrasfai(3)),
        "Vega_2": vega(2),
    }
    print("== sanity: triangle-freeness and sizes")
    for name, (n, E) in graphs.items():
        print(f"{name}: n={n} e={len(E)} triangle_free={is_triangle_free(n, E)}")
    # Reject test: a triangle must be detected.
    assert not is_triangle_free(3, {(0, 1), (1, 2), (0, 2)})

    print("== exact beta at uniform weights (known values: C5 1/50, Petersen 1/50, Clebsch 1/64)")
    for name, (n, E) in graphs.items():
        b = beta_exact(n, E, [Fr(1, n)] * n)
        print(f"{name}: beta(uniform) = {b} = {float(b):.6f}")

    print("== cross-check pipage formula against brute force on integer blow-ups")
    checks = [("C5", [2, 2, 2, 2, 2]), ("C5", [1, 2, 3, 1, 2]), ("C5", [3, 1, 1, 3, 2]),
              ("Petersen", [1] * 10), ("Petersen", [2, 1, 1, 1, 2, 1, 1, 1, 1, 1]),
              ("Andrasfai_3", [1, 2, 1, 1, 2, 1, 2, 2]), ("Vega_2", [1] * 13),
              ("Vega_2", [2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1])]
    ok = True
    for name, sizes in checks:
        n, E = graphs[name]
        bf, N = brute_blowup(n, E, sizes)
        w = [Fr(s, N) for s in sizes]
        b = beta_exact(n, E, w, half=Fr(N // 2, N))
        match = (b * N * N == bf)
        ok &= match
        print(f"{name} sizes={sizes}: brute={bf}  N^2*beta={b * N * N}  match={match}")
    print("ALL_MATCH" if ok else "MISMATCH")

    print(f"== NUMERICAL search for large beta (seed={args.seed}); evidence only, not a bound")
    for name in ["C5", "Petersen", "Andrasfai_3", "Vega_2"]:
        n, E = graphs[name]
        best = (-1, None)
        for _ in range(args.restarts):
            b, w = local_search(n, E, rng, args.iters)
            if b > best[0]:
                best = (b, w)
        # re-evaluate the best point exactly, rounded to a rational
        wq = [Fr(round(x * 10**6), 10**6) for x in best[1]]
        s = sum(wq); wq = [x / s for x in wq]
        bq = beta_exact(n, E, wq)
        print(f"{name}: max beta found = {best[0]:.6f}  (exact at rounded point: {float(bq):.6f};"
              f" 1/50 = 0.020000)  weights={[round(x, 3) for x in best[1]]}")


if __name__ == "__main__":
    main()
