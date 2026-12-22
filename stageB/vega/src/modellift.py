"""modellift.py > lift.txt : lifted finite problem (search side, not trusted).
variables 0..13: block masses w; 14+2k: x_k0 = e_k/w_p (mean mass of q-neighbours of a point of p), 15+2k: x_k1 = e_k/w_q, for the k-th partial pair (p,q)
file: "K kb m nf nq", K.. : kb x kb full adjacency, m pairs, nf root forms (first K = coordinates), nq quadratic forms >= 0 (coefficients over monomials i<=j)"""
import sys
from model import build
Mo=build(2,'half',2); n=Mo['n'] if 'n' in Mo else 14; m=Mo['m']; P=Mo['pairs']; K=n+2*m
X=lambda k,side: n+2*k+side
forms=[[int(i==j) for j in range(K)] for i in range(K)]
base=[list(f)+[0]*(2*m) for f in Mo['forms'][n:]]; forms+=base
for k,(p,q) in enumerate(P):
    for side,o in ((0,q),(1,p)): f=[0]*K; f[o]=1; f[X(k,side)]=-1; forms.append(f)
nl=0; quads=[]
idx={}; c=0
for i in range(K):
    for j in range(i,K): idx[i,j]=idx[j,i]=c; c+=1
NM=c
for d,ce in Mo['quad']:
    piv=None
    if not (sum(1 for x in ce if x)==1 and len(d)==1) :
        S=None
        for key in d:
            S=set(key) if S is None else S&set(key)
        if S and len(S)==1: piv=next(iter(S))
    if piv is None:
        if len(d)==1: continue                      # e <= w_p w_q : now linear
        v=[0]*NM
        for key,x in d.items(): v[idx[key]]+=x
        for k,x in enumerate(ce): v[idx[P[k][0],X(k,0)]]+=x
        quads.append(v); continue
    f=[0]*K
    for (a,b),x in d.items(): f[b if a==piv else a]+=x
    for k,x in enumerate(ce):
        if x: assert piv in P[k]; f[X(k,P[k].index(piv))]+=x
    from math import gcd
    g=0
    for x in f: g=gcd(g,x)
    forms.append([x//g for x in f]); nl+=1
for k,(p,q) in enumerate(P):                         # w_p x_k0 = w_q x_k1
    for s in (1,-1): v=[0]*NM; v[idx[p,X(k,0)]]+=s; v[idx[q,X(k,1)]]-=s; quads.append(v)
for j in range(0,m,3):
    for h in range(3):                               # hub D: 2AB >= e_AB + A x_{D->B} + B x_{D->A};  pairs k0=(A,B), k1=(B,D), k2=(D,A)
        k0,k1,k2=j+h,j+(h+1)%3,j+(h+2)%3; A,B=P[k0]; assert P[k1][0]==B and P[k2][1]==A; v=[0]*NM
        v[idx[A,B]]+=2; v[idx[A,X(k0,0)]]-=1; v[idx[A,X(k1,1)]]-=1; v[idx[B,X(k2,0)]]-=1; quads.append(v)
seen=[]; 
for f in forms:
    if f not in seen: seen.append(f)
forms=seen
print(K,n,m,len(forms),len(quads))
for i in range(n): print(*Mo['F'][i])
for p,q in P: print(p,q)
for f in forms: print(*f)
for v in quads: print(*v)
print("linear from averages",nl,"forms",len(forms),"quads",len(quads),file=sys.stderr)
