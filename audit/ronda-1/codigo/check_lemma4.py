#!/usr/bin/env python3
"""Uso: check_lemma4.py semilla muestras [archivo con graph6: usa esos grafos con pesos casi balanceados]
Auditor: Lema 4. (A) identidades con sympy; (B) ejecuta el argumento del borrador, paso a paso y con
fracciones exactas, sobre grafos sin triangulos y pesos al azar, comprobando cada desigualdad intermedia."""
import random, sys
from fractions import Fraction as Q
import sympy as sp
a, b, u, y = sp.symbols('a b u y')
t = sp.Rational(1, 2) - a; c = sp.Rational(1, 2) - b; d = 1 - a - b
h = c - u
assert sp.expand(b/2*h + u*h + h**2/4 - (b*c/2 + c**2/4 + u*(c-b)/2 - sp.Rational(3, 4)*u**2)) == 0
Phi = t*(b-a) + (t+b/2)*y - d*t/2 + b*c/2 + c**2/4 + y*(c-b)/2 - sp.Rational(3, 4)*y**2
assert sp.expand(sp.diff(Phi, y).subs(y, d/2) - (b-a)/4) == 0 and sp.diff(Phi, y, 2) == -sp.Rational(3, 2)
S1 = sp.expand(Phi.subs(y, d/2))
assert sp.diff(S1, b, 2) == -sp.Rational(3, 8)
assert sp.expand(sp.diff(S1, b).subs(b, a) - (1-3*a)/2) == 0
assert sp.expand(S1.subs(b, a) - a/2*t) == 0
C1 = t*(b-a) + b/2*c
assert sp.expand(C1.subs(b, a) - a/2*t) == 0 and sp.expand(sp.diff(C1, b) - (sp.Rational(3, 4)-a-b)) == 0
assert (a/2*t).subs(a, sp.Rational(2, 5)) == sp.Rational(1, 50)
print("A. identidades: OK")

rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
H = Q(1, 2)
def g6(x):
    n = ord(x[0])-63; adj = [0]*n; k = 0
    for j in range(1, n):
        for i in range(j):
            if (ord(x[1+k//6])-63) >> (5-k % 6) & 1: adj[i] |= 1 << j; adj[j] |= 1 << i
            k += 1
    return n, adj
CORES = [l.split()[0] for l in open(sys.argv[3])] if len(sys.argv) > 3 else []
def run(n, p):
    adj = [0]*n
    base = None
    if CORES:
        n, adj = g6(rnd.choice(CORES)); p = 0; z = rnd.choice([1, 2, 5, 20]); base = [z*10 + rnd.randint(-z*rnd.choice([1,3,9]), z) for _ in range(n)]
    pairs = [(i, j) for i in range(n) for j in range(i)]; rnd.shuffle(pairs)
    for i, j in pairs:
        if rnd.random() < p and not adj[i] & adj[j]:
            adj[i] |= 1 << j; adj[j] |= 1 << i
    w = [rnd.choice([0, 1, 1, 2, 3, rnd.randint(1, 30)]) for _ in range(n)]
    if base: w = [max(0, x) for x in base]
    s = sum(w)
    if not s: return None
    w = [Q(x, s) for x in w]
    W = lambda X: sum((w[i] for i in range(n) if X >> i & 1), Q(0))
    best = (Q(-1), 0)
    def ind(X, cand):
        nonlocal best
        if not cand:
            best = max(best, (W(X), X)); return
        v = cand.bit_length()-1
        ind(X | 1 << v, cand & ~(1 << v) & ~adj[v])
        if adj[v] & cand: ind(X, cand & ~(1 << v))
    ind(0, (1 << n)-1)
    a, A = best
    if a < Q(2, 5): return None
    def cost(f): return sum((f[i]*f[j] for i in range(n) for j in range(i) if adj[i] >> j & 1), Q(0))
    def half(f): assert sum(f) == H and all(0 <= f[i] <= w[i] for i in range(n)); return cost(f)
    def fill(X, need, cap):   # reparte 'need' sobre X respetando cap
        g = [Q(0)]*n
        for i in range(n):
            if X >> i & 1:
                g[i] = min(cap[i], need); need -= g[i]
        assert need == 0; return g
    if a >= H: assert half(fill(A, H, w)) == 0; return 'a>=1/2'
    t = H-a; B = A
    while True:
        assert W(B) < H
        v = next((v for v in range(n) if not B >> v & 1 and W(adj[v] & B) <= t), None)
        if v is None: break
        if W(B)+w[v] >= H:
            f = [w[i] if B >> i & 1 else Q(0) for i in range(n)]; f[v] = H-W(B)
            assert half(f) <= t*t <= Q(1, 100); return 'voraz'
        B |= 1 << v
    b = W(B); e = [W(adj[v] & B) for v in range(n)]; full = (1 << n)-1
    fB = [w[i] if B >> i & 1 else Q(0) for i in range(n)]
    assert cost(fB) <= t*(b-a)
    C = sum(1 << v for v in range(n) if not B >> v & 1 and e[v] > b/2)
    assert all(not (C >> v & 1 and adj[v] & C) for v in range(n)) and W(C) <= a
    D = full & ~(B | C); d = 1-a-b; assert W(D) >= d > 0
    order = list(range(n)); rnd.shuffle(order)
    de = [Q(0)]*n; r = d
    for i in order:
        if D >> i & 1: de[i] = min(w[i], r); r -= de[i]
    assert r == 0
    c = H-b; bound = a/2*(H-a); assert bound <= Q(1, 50)
    dl = lambda X: sum((de[i] for i in range(n) if X >> i & 1), Q(0))
    for v in range(n):
        if B >> v & 1 and dl(adj[v]) >= c:
            g = fill(adj[v] & D, c, de)
            assert half([fB[i]+g[i] for i in range(n)]) <= t*(b-a)+b/2*c <= bound; return 'caso1'
    exp = Q(0); mn = Q(9)
    for v in range(n):
        if B >> v & 1:
            uu = dl(adj[v]); hh = c-uu; p_ = hh/(d-uu); assert 0 < p_ <= 1
            f = [fB[i] + (de[i] if adj[v] >> i & 1 else p_*de[i]) for i in range(n)]
            z = half(f); exp += w[v]/b*z; mn = min(mn, z)
    assert exp <= bound and mn <= bound
    return 'caso2'
from collections import Counter
K = Counter()
N = int(sys.argv[2]) if len(sys.argv) > 2 else 25000
for _ in range(N): K[run(rnd.randint(5, 13), rnd.choice([.3, .5, .8, 1]))] += 1
print("B.", dict(K))
