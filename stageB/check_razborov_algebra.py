#!/usr/bin/env python3
"""Exact symbolic check (sympy) of the algebra used in Lemma R of DRAFT_PROOF.md
(alpha >= 2/5 implies a half of cost <= 1/50; the argument is Razborov's, Theorem 3.6 of arXiv:2104.09406).
All quantities are unordered edge weights (each edge counted once), total mass 1.
  a = w(A), b = w(B), t = 1/2 - a, d = w(D) = 1 - a - b, x = e(B,D)."""
from sympy import symbols, Rational as Q, diff, expand, simplify, factor
a,b,x,u,h=symbols('a b x u h',real=True); t=Q(1,2)-a; d=1-a-b
ok=[]
def check(name,cond): ok.append(bool(cond)); print(("ok   " if cond else "FAIL ")+name)
# Case 1: cost <= t(b-a) + (b/2)(1/2-b) =: C1
C1=t*(b-a)+b/2*(Q(1,2)-b)
check("C1 concave in b", diff(C1,b,2)==-1)
check("dC1/db at b=a is (3/4-2a) <= 0 for a>=3/8", simplify(diff(C1,b).subs(b,a)-(Q(3,4)-2*a))==0)
check("C1(b=a) = (a/2)(1/2-a)", simplify(C1.subs(b,a)-a/2*(Q(1,2)-a))==0)
# Case 2 for a fixed centre v0: u=w(E), h=1/2-b-u (mass taken from F)
#   cost <= t(b-a) + e(B,E) + (b/2)h + u h + h^2/4
H=Q(1,2)-b-u
C2=t*(b-a)+b/2*H+u*H+H**2/4
check("C2 concave in u", diff(C2,u,2)==Q(-3,2))
# averaging: E[u] = x/b ; E[e(B,E)] <= (1/b)(x(t+b/2) - d t b/2)
S=C2.subs(u,x/b)+(x*(t+b/2)-d*t*b/2)/b
check("S concave in x", simplify(diff(S,x,2)+Q(3,2)/b**2)==0)
check("dS/dx at x=b d/2 equals (b-a)/(4b) >= 0", simplify(diff(S,x).subs(x,b*d/2)-(b-a)/(4*b))==0)
S1=expand(simplify(S.subs(x,b*d/2)))
S1dd=simplify(diff(S1,b,2)); print("     S1 =",S1,"; second derivative",S1dd)
check("S1 is a quadratic polynomial in b, concave", simplify(diff(S1,b,3))==0 and simplify(diff(S1,b,2))<0)
check("dS1/db at b=a is (1-3a)/2 < 0 for a>1/3", simplify(diff(S1,b).subs(b,a)-(1-3*a)/2)==0)
check("S1(b=a) = (a/2)(1/2-a)", simplify(S1.subs(b,a)-a/2*(Q(1,2)-a))==0)
f=a/2*(Q(1,2)-a)
check("f(2/5) = 1/50 and f' = 1/4-a <= 0 on a>=2/5", f.subs(a,Q(2,5))==Q(1,50) and simplify(diff(f,a)-(Q(1,4)-a))==0)
print("ALL OK" if all(ok) else "FAILED"); raise SystemExit(0 if all(ok) else 1)
