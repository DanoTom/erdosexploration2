#!/usr/bin/env python3
"""semantic_test.py [seed] [rounds] -- does the algebra of verify_vega.py mean what DRAFT_PROOF.md says?
Takes random weighted words (concrete Vega configurations of random length), builds the explicit graph, and compares with exact rationals:
  1. the 14 blocks are joined completely, partially or not at all as the verifier assumes;
  2. every form of MEAN is >= 0 with alpha (largest independent weight) in place of 2s/5, and every relation of INEQ is >= 0;
  3. half_cost is exactly the cost of the concrete half;
  4. in order_cost, I is a lower bound for the integral of g, and some arc costs at most (h - gbar)^2/2 (circular order lemma).
This is a test of the program and of the formulas, not a proof. Standard library only."""
import sys, random
from fractions import Fraction as Fr
import verify_vega as V
n = V.n
def run(seed, rounds):
    rnd = random.Random(seed); cnt = dict(configurations=0, inequalities=0, halves=0, orders=0, arcs_equal=0, mean_equal=0)
    for _ in range(rounds):
        L = rnd.randint(2, 13); word = [i % 3 for i in range(L)] if rnd.random() < .5 else [rnd.randrange(3) for _ in range(L)]
        iw = [Fr(rnd.choice([0, 1, 1, 2, 3, 5])) for _ in word]; ow = [Fr(rnd.choice([0, 0, 1, 2, 4])) for _ in range(8)]; rho = sum(iw)
        W = []; acc = Fr(0)                                         # (type, part, weight), cut at half of the inner mass
        for t, x in zip(word, iw):
            if acc < rho / 2 < acc + x: W += [(t, 0, rho / 2 - acc), (t, 1, acc + x - rho / 2)]
            else: W.append((t, 0 if acc + x <= rho / 2 else 1, x))
            acc += x
        for t in range(3):                                          # a letter of weight 0 of every type in both parts, so that all means exist
            for part in (0, 1): first = [i for i, z in enumerate(W) if z[1] == part]; W.insert(rnd.randint(first[0], first[-1] + 1) if first else (0 if part == 0 else len(W)), (t, part, Fr(0)))
        vs = [("o", i, ow[i], i) for i in range(8)] + [("i", t, x, V.block(t, part)) for t, part, x in W]; N = len(vs); w = [v[2] for v in vs]; b = [v[3] for v in vs]; s = sum(w)
        if s == 0: continue
        def adj(i, j):
            if i > j: i, j = j, i
            if j < 8: return V.outer_adjacent(V.OUTER[i], V.OUTER[j])
            if i < 8: return V.TYPE.get(V.OUTER[i]) == vs[j][1]
            return vs[j][1] == (vs[i][1] + 1) % 3
        A = [[i != j and adj(i, j) for j in range(N)] for i in range(N)]
        assert not any(A[i][j] and A[j][k] and A[i][k] for i in range(N) for j in range(i) for k in range(j)), "triangle"
        B = [sum(w[i] for i in range(N) if b[i] == c) for c in range(n)]
        for i in range(N):
            for j in range(i):
                if not (b[i] != b[j] and (b[i], b[j]) in V.DEG): assert A[i][j] == V.FULL[b[i]][b[j]]
        B += [Fr(0)] * (V.V - n)
        for (P, Q), d in V.DEG.items():                             # mean degree from block P to block Q
            pts = [i for i in range(N) if b[i] == P]; tot = B[P]; deg = lambda i: sum((w[j] for j in range(N) if b[j] == Q and A[i][j]), Fr(0))
            B[d] = sum(w[i] * deg(i) for i in pts) / tot if tot else sum(deg(i) for i in pts) / len(pts)
        assert all(type(x) is Fr for x in B)
        ev = lambda v: sum(c * B[i] * B[j] for (i, j), c in ((p, v[V.IDX[p]]) for p in V.IDX if p[0] <= p[1]))
        nb = [sum(1 << j for j in range(N) if A[i][j]) for i in range(N)]; best = [Fr(0)]
        def mis(i, ban, cur, rest):
            if cur + rest <= best[0]: return
            if i == N: best[0] = cur; return
            if not ban >> i & 1: mis(i + 1, ban | nb[i], cur + w[i], rest - w[i])
            mis(i + 1, ban, cur, rest - w[i])
        mis(0, 0, Fr(0), s); alpha = best[0]; cnt["configurations"] += 1
        for v in V.INEQ: assert ev(v) >= 0, "relation"; cnt["inequalities"] += 1
        for f in V.MEAN:
            k = max(f[:n]); x = sum(c * y for c, y in zip(f, B)) + (0 if k == 1 else Fr(5 * k, 2) * (alpha - Fr(2, 5) * s))
            assert k in (1, 2, 4) and x >= 0, ("mean form", f, x); cnt["inequalities"] += 1; cnt["mean_equal"] += x == 0
        for _ in range(12):                                         # halves
            order = list(range(n)); rnd.shuffle(order); T = 0; m = Fr(0)
            for p in order:
                if m + B[p] >= s / 2: break
                T |= 1 << p; m += B[p]
            rem = s / 2 - m; th = rem / B[p] if B[p] else Fr(0); f = [w[i] if T >> b[i] & 1 else th * w[i] if b[i] == p else Fr(0) for i in range(N)]
            assert sum(f) == s / 2; cost = sum(f[i] * f[j] for i in range(N) for j in range(i) if A[i][j])
            v, cond = V.half_cost(T, p); assert all(sum(x * y for x, y in zip(c, B)) >= 0 for c in cond), "half: conditions"; assert 200 * cost == ev(v), ("half", T, p, 200 * cost, ev(v)); cnt["halves"] += 1
        for _ in range(12):                                         # circular orders of blocks, points of a block in the order of the word
            S = rnd.sample(range(n), rnd.randint(2, 11)); fr = [i for i in range(n) if i not in S and not any(V.touch(i, j) for j in S)]; O = 0
            for i in fr:
                if not any(O >> j & 1 and V.touch(i, j) for j in range(n)): O |= 1 << i
            v, cond = V.order_cost(O, S); wO = sum(B[i] for i in range(n) if O >> i & 1); wS = sum(B[i] for i in S); h = s / 2 - wO
            if wS == 0 or h < 0 or h > wS: continue
            pts = [i for c in S for i in range(N) if b[i] == c and w[i] > 0]; M = len(pts); integral = Fr(0)
            for a in range(M):                                      # integral of g over the points of pts[a]
                run_ = Fr(0); seen = [pts[a]]
                for d in range(1, M):
                    j = pts[(a + d) % M]
                    if any(A[j][q] for q in seen): break
                    run_ += w[j]; seen.append(j)
                integral += w[pts[a]] * (w[pts[a]] / 2 + run_)
            I = (4 * s * s + 40 * wS * (3 * s / 10 - wO) - ev(v)) / 40; assert I <= integral, ("order integral", I, integral)
            bound = max(Fr(0), h - integral / wS) ** 2 / 2; pos = [Fr(0)]
            for i in pts: pos.append(pos[-1] + w[i])
            def arc(x):
                f = {}
                for shift in (0, wS):
                    for a, i in enumerate(pts): f[i] = f.get(i, 0) + max(Fr(0), min(x + h, pos[a + 1] + shift) - max(x, pos[a] + shift))
                assert sum(f.values()) == h and all(f[i] <= w[i] for i in f); return sum(f[i] * f[j] for i in f for j in f if i < j and A[i][j])
            starts = sorted({(p + o) % wS for p in pos for o in (0, -h)}); starts = sorted(set(starts) | {(x + y) / 2 for x, y in zip(starts, starts[1:])})
            m = min(arc(x) for x in starts); assert m <= bound, ("arc", m, bound); cnt["orders"] += 1; cnt["arcs_equal"] += m == bound
    return cnt
if __name__ == "__main__":
    print("OK", run(int(sys.argv[1]) if len(sys.argv) > 1 else 1, int(sys.argv[2]) if len(sys.argv) > 2 else 150))
