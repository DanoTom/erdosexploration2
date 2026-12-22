#!/usr/bin/env python3
"""count_mtf.py -- cross-check of the core lists (shares no code with mtf_filter.c / geng).
Every maximal triangle-free (mtf) graph on n vertices is, uniquely up to isomorphism, a blow-up of a
twin-free mtf graph Q ("core") with positive class sizes. Hence
   #mtf(n) = sum over cores Q of  #orbits of Aut(Q) on compositions of n into |Q| positive parts,
which Burnside's lemma computes from the cycle types of Aut(Q). The totals are compared with OEIS A216783.
usage: count_mtf.py listfile..."""
import sys
from fractions import Fraction
from collections import Counter
EXPECT={1:1,2:1,3:1,4:2,5:3,6:4,7:6,8:10,9:16,10:31,11:61,12:147,13:392}   # OEIS A216783
def dec(s):
    n=ord(s[0])-63; bits=[]; 
    for c in s[1:]:
        x=ord(c)-63; bits+=[x>>5&1,x>>4&1,x>>3&1,x>>2&1,x>>1&1,x&1]
    adj=[set() for _ in range(n)]; it=iter(bits)
    for j in range(n):
        for i in range(j):
            if next(it): adj[i].add(j); adj[j].add(i)
    return adj
def auts(adj):
    n=len(adj); out=[]; order=sorted(range(n),key=lambda v:-len(adj[v]))
    def go(m,used):
        i=len(m)
        if i==n: out.append(dict(m)); return
        v=order[i]
        for c in range(n):
            if c in used or len(adj[c])!=len(adj[v]): continue
            if all((u in adj[v])==(m[u] in adj[c]) for u in m):
                m[v]=c; used.add(c); go(m,used); used.discard(c); del m[v]
    go({},set()); return out
def cyc(p):
    seen=set(); t=[]
    for v in p:
        if v not in seen:
            l=0; x=v
            while x not in seen: seen.add(x); x=p[x]; l+=1
            t.append(l)
    return tuple(sorted(t))
N=max(EXPECT); total=[Fraction(0)]*(N+1); total[1]+=0; cores=Counter(); bad=0
lines=["@"]+[l.strip() for f in sys.argv[1:] for l in open(f) if l.strip()]
for s in lines:
    adj=dec(s); n=len(adj)
    # own check of the three defining properties
    for i in range(n):
        for j in range(i):
            common=adj[i]&adj[j]
            if (j in adj[i])==bool(common): bad+=1        # adjacent <=> no common neighbour
            if adj[i]==adj[j]: bad+=1
    cores[n]+=1
    A=auts(adj)
    if n==1: 
        for m in range(1,2): total[m]+=1                  # one class: only n=1 is maximal
        continue
    for t,c in Counter(cyc(p) for p in A).items():
        ser=[0]*(N+1); ser[0]=1                            # product over cycles of x^l/(1-x^l)
        for l in t:
            new=[0]*(N+1)
            for m in range(l,N+1): new[m]=ser[m-l]+new[m-l]
            ser=new
        for m in range(N+1): total[m]+=Fraction(c*ser[m],len(A))
print("cores per order:",dict(sorted(cores.items())))
mx=max(cores); ok=bad==0
for n in range(1,mx+1):
    good=total[n]==EXPECT[n]; ok&=good; print(n,total[n],"expected",EXPECT[n],"ok" if good else "MISMATCH")
print("ALL OK" if ok else "FAILED"); sys.exit(0 if ok else 1)
