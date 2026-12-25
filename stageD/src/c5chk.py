# is every set with min T = 0.08 the preimage of {2,3} (= {1,4} up to automorphism) under a hom onto Z5?
import sys,itertools
from fractions import Fraction as F
def sets_at(md):
    # brute force over symmetric sum-free unions of +-classes, keep those with min T == 2/25 exactly
    n=1
    for m in md: n*=m
    el=list(itertools.product(*map(range,md)));neg=lambda e:tuple(-x%m for x,m in zip(e,md));add=lambda a,b:tuple((x+y)%m for x,y,m in zip(a,b,md))
    cls=[];seen=set()
    for e in el[1:]:
        if e in seen: continue
        c={e,neg(e)};seen|=c;cls.append(sorted(c))
    chars=[c for c in el if any(c)];out=[]
    def T(D,ch): return sum(1-2*min(q,1-q) for s in D for q in [sum(F(a*x,m) for a,x,m in zip(ch,s,md))%1])/n
    def rec(i,D):
        if i==len(cls):
            if D and min(T(D,c) for c in chars)==F(2,25): out.append(frozenset(D))
            return
        rec(i+1,D)
        E=D|set(cls[i])
        if not any(add(a,b) in E for a in E for b in E): rec(i+1,E)
    rec(0,set());return el,out
for md in ([5],[10],[15],[5,5],[2,10]):
    el,S=sets_at(md);ok=0
    for D in S:
        # find a hom phi onto Z5 with D = phi^{-1}{2,3}
        good=any(D==frozenset(e for e in el if sum(a*x for a,x in zip(c,e))%5 in (2,3)) for c in itertools.product(range(5),repeat=len(md)) if any((a*(m//5 if m%5==0 else 0))%5 for a,m in zip(c,md)) or True)
        ok+=good
    print(md,'sets at 0.08:',len(S),'of which C5 preimages:',ok)
