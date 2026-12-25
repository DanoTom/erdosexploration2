# independent exact recomputation: sum-free, symmetric, min over all characters
import sys,itertools
from fractions import Fraction as F
for line in sys.stdin:
    if ' D=' not in line: print(line.strip());continue
    h,d=line.rstrip().split(' D=');md=list(map(int,h.split(' n=')[0].split()[1:]));b=float(h.split('best ')[1].split()[0]);D=set()
    for w in d.split():
        e=tuple(map(int,w.split(',')));D|={e,tuple(-x%m for x,m in zip(e,md))}
    n=1
    for m in md:n*=m
    ok=not any(tuple((x+y)%m for x,y,m in zip(p,q,md)) in D for p in D for q in D)
    T=min(sum(1-2*min(ph,1-ph) for s in D for ph in [sum(F(a*x,m) for a,x,m in zip(ch,s,md))%1])/n for ch in itertools.product(*map(range,md)) if any(ch)) if D and n<=140 else None
    print(h[:60],'| check: sumfree',ok,'T',None if T is None else f'{float(min(T,F(len(D),2*n))):.5f}', '' if T is None or abs(float(min(T,F(len(D),2*n)))-b)<2e-5 else '<<< MISMATCH')
