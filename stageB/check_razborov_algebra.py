#!/usr/bin/env python3
"""Exact check (standard library only) of the polynomial identities used in Lemma 4 of DRAFT_PROOF.md
(an independent set of weight >= 2/5 gives a half of cost <= 1/50; the argument is Razborov's,
arXiv:2104.09406, Theorem 3.6).  Polynomials in a, b, y with rational coefficients.
  a = w(A), b = w(B), t = 1/2 - a, c = 1/2 - b, d = 1 - a - b, y = E[u]."""
from fractions import Fraction as Q
class P(dict):
    """polynomial: {(i,j,k): coefficient of a^i b^j y^k}"""
    def __init__(s, d=()): super().__init__({m: Q(c) for m, c in dict(d).items() if c != 0})
    def __add__(s, o): o = lift(o); return P({m: s.get(m, 0) + o.get(m, 0) for m in {*s, *o}})
    def __mul__(s, o):
        o = lift(o); r = {}
        for m, c in s.items():
            for n, e in o.items(): z = tuple(x + y for x, y in zip(m, n)); r[z] = r.get(z, 0) + c * e
        return P(r)
    __radd__ = __add__; __rmul__ = __mul__
    def __neg__(s): return s * -1
    def __sub__(s, o): return s + (-lift(o))
    def __rsub__(s, o): return lift(o) - s
    def __pow__(s, n): return s * s ** (n - 1) if n > 1 else s
    def diff(s, v): return P({tuple(x - (i == v) for i, x in enumerate(m)): c * m[v] for m, c in s.items() if m[v]})
    def sub(s, v, q):
        r = P()
        for m, c in s.items():
            term = P({tuple(0 if i == v else x for i, x in enumerate(m)): c})
            for _ in range(m[v]): term = term * q
            r = r + term
        return r
def lift(x): return x if isinstance(x, P) else P({(0, 0, 0): x})
a, b, y = P({(1,0,0): 1}), P({(0,1,0): 1}), P({(0,0,1): 1}); A, B, Y = 0, 1, 2
t, c, d = Q(1,2) - a, Q(1,2) - b, 1 - a - b
res = []
def eq(name, p, q): res.append(lift(p) - lift(q) == {}); print(("ok    " if res[-1] else "FAIL  ") + name)
target = Q(1,2) * a * (Q(1,2) - a)
# Case 1
C1 = t * (b - a) + Q(1,2) * b * c
eq("C1' (b) = 3/4 - a - b", C1.diff(B), Q(3,4) - a - b)
eq("C1 at b=a is (a/2)(1/2-a)", C1.sub(B, a), target)
# Case 2: t(b-a) + E[e(B,E)] + (b/2)h + u h + h^2/4 with h = c-u, and E[e(B,E)] <= y(t+b/2) - d t/2
h = c - y
Phi = t * (b - a) + y * (t + Q(1,2) * b) - Q(1,2) * d * t + Q(1,2) * b * h + y * h + Q(1,4) * h ** 2
eq("(b/2)h + uh + h^2/4 = bc/2 + c^2/4 + u(c-b)/2 - (3/4)u^2", Q(1,2)*b*h + y*h + Q(1,4)*h**2, Q(1,2)*b*c + Q(1,4)*c**2 + Q(1,2)*y*(c-b) - Q(3,4)*y**2)
eq("Phi''(y) = -3/2", Phi.diff(Y).diff(Y), Q(-3,2))
eq("Phi'(d/2) = (b-a)/4", Phi.diff(Y).sub(Y, Q(1,2) * d), Q(1,4) * (b - a))
S1 = Phi.sub(Y, Q(1,2) * d)
eq("S1''(b) = -3/8", S1.diff(B).diff(B), Q(-3,8))
eq("S1'(a) = (1-3a)/2", S1.diff(B).sub(B, a), Q(1,2) * (1 - 3 * a))
eq("S1 at b=a is (a/2)(1/2-a)", S1.sub(B, a), target)
eq("((a/2)(1/2-a))' = 1/4 - a", target.diff(A), Q(1,4) - a)
eq("(a/2)(1/2-a) at a=2/5 is 1/50", target.sub(A, lift(Q(2,5))), Q(1,50))
# the checker must be able to reject
bad = target.sub(A, lift(Q(2,5))) - lift(Q(1,51)) == {}
print("ok    control: a false identity is detected" if not bad else "FAIL  control"); res.append(not bad)
print("ALL OK" if all(res) else "FAILED"); raise SystemExit(0 if all(res) else 1)
