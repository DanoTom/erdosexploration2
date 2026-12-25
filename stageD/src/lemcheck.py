# Lemma check: (1) the fractional window half has mass 1/2 and cost <= T(chi)/4, computed exactly; (2) brute-force best floor(n/2)-set <= n^2 T/4
import itertools,random
from fractions import Fraction as F
from harm import S as SETS,sym
def check(md,D,brute=True):
    n=1
    for m in md: n*=m
    el=list(itertools.product(*map(range,md)));ix={e:i for i,e in enumerate(el)};add=lambda a,b:tuple((x+y)%m for x,y,m in zip(a,b,md))
    E=[(ix[x],ix[add(x,s)]) for x in el for s in D if ix[x]<ix[add(x,s)]]
    worst=None
    for ch in itertools.product(*map(range,md)):
        if not any(ch): continue
        ph=lambda x:sum(F(a*c,m) for a,c,m in zip(ch,x,md))%1
        m=max(ph(x).denominator for x in el)       # order of chi
        cls=lambda x:int(ph(x)*m)
        g=[F(1)]*(m//2)+([F(1,2)] if m%2 else [])+[F(0)]*(m-(m+1)//2)
        f=[g[cls(x)]/n for x in el];mass=sum(f);cost=sum(f[a]*f[b] for a,b in E)
        T=sum(1-2*min(ph(s),1-ph(s)) for s in D)/n
        assert mass==F(1,2) and cost<=T/4,(md,ch,mass,cost,T/4)
        worst=T if worst is None or T<worst else worst
    best=None
    if brute:
        h=n//2;adj=[set() for _ in range(n)]
        for a,b in E: adj[a].add(b);adj[b].add(a)
        best=min(sum(1 for a in S for b in adj[a] if b in S)//2 for S in map(set,itertools.combinations(range(n),h)))
    return n,worst,best
for g in ('C5','C13 cubes','Clebsch','Z19','Z21','Z4^2'):
    md,D=SETS[g];D=sym(md,D);n,T,b=check(md,D,brute=n_ok if (n_ok:=True) else False) if True else None
    print(f'{g:10s} n={n:2d}: window halves exact, mass 1/2, cost <= T/4 for every character | min T {float(T):.5f}: bound n^2 T/4 = {float(n*n*T/4):.3f} edges; brute-force best half: {b} edges; n^2/50 = {n*n/50:.2f}',flush=True)
