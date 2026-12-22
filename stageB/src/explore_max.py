#!/usr/bin/env python3
"""explore_max.py -- NUMERICAL exploration only (floats). [NUMERICO]
For each graph6 core F read from a file, locate local maxima of beta(F,w) over the
simplex (optionally intersected with w(I)<=2/5 for all maximal independent I),
by sequential linear programming on the active pipage pieces (T,p).
"""
import sys, argparse, itertools, json
import numpy as np
from scipy.optimize import linprog

def dec(s):
    n=ord(s[0])-63; bits=[]
    for c in s[1:]:
        v=ord(c)-63; bits+= [(v>>(5-k))&1 for k in range(6)]
    A=np.zeros((n,n),dtype=np.int8); k=0
    for j in range(1,n):
        for i in range(j):
            if bits[k]: A[i,j]=A[j,i]=1
            k+=1
    return A

def max_indep(A):
    n=len(A); nb=[sum(1<<j for j in range(n) if A[i,j]) for i in range(n)]
    non=[((1<<n)-1)&~nb[i]&~(1<<i) for i in range(n)]
    out=[]
    def bk(R,P,X):
        if not P and not X: out.append(R); return
        u=max((v for v in range(n) if (P|X)>>v&1), key=lambda v: bin(P&non[v]).count("1"))
        Q=P&~non[u]
        while Q:
            v=(Q&-Q).bit_length()-1; b=1<<v
            bk(R|b,P&non[v],X&non[v]); P&=~b; X|=b; Q&=~b
    bk(0,(1<<n)-1,0); return out

class Beta:
    def __init__(s,A):
        s.A=A.astype(float); n=s.n=len(A)
        m=np.arange(1<<n); s.M=((m[:,None]>>np.arange(n))&1).astype(float)
    def pieces(s,w,tol=0.0):
        n=s.n; W=s.M@w; ok=np.where(W<=0.5+1e-12)[0]
        X=s.M[ok]*w; D=X@s.A; e=0.5*(D*X).sum(1); r=0.5-W[ok]
        val=e[:,None]+r[:,None]*D
        bad=(s.M[ok]>0)|(w[None,:]<r[:,None]-1e-12)
        val[bad]=np.inf
        b=val.min()
        if tol<=0: return b
        I=np.argwhere(val<=b+tol)
        return b,[(ok[i],p,val[i,p]) for i,p in I]
    def grad(s,T,p,w):
        x=s.M[T]*w; h=0.5*w.sum(); fp=h-x.sum(); f=x.copy(); f[p]=fp
        d=s.A@f
        return s.M[T]*(d-d[p])+0.5*d[p]

def ascend(B,w,cons,iters=60,r0=0.05,cap=600):
    n=B.n; r=r0; b=B.pieces(w)
    for it in range(iters):
        b,P=B.pieces(w,tol=max(2.5*r*0.5,1e-7))
        P=sorted(P,key=lambda t:t[2])[:cap]
        # variables: d (n), t ; maximise t
        Aub=[];bub=[]
        for T,p,v in P:
            g=B.grad(T,p,w); Aub.append(np.r_[-g,1.0]); bub.append(v)
        for I in cons:
            Aub.append(np.r_[I,0.0]); bub.append(max(0,0.4-I@w))
        res=linprog(np.r_[np.zeros(n),-1.0],A_ub=np.array(Aub),b_ub=np.array(bub),
             A_eq=np.r_[np.ones(n),0.0][None,:],b_eq=[0.0],
             bounds=[(max(-r,-w[i]),r) for i in range(n)]+[(None,None)],method="highs")
        if res.status!=0: r/=2; continue
        nw=np.clip(w+res.x[:n],0,None); nw/=nw.sum(); nb=B.pieces(nw)
        if nb>b+1e-12: w=nw; b=nb; r=min(r*1.5,0.1)
        else:
            r/=3
            if r<1e-7: break
    return b,w

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("file"); ap.add_argument("--starts",type=int,default=20)
    ap.add_argument("--seed",type=int,default=128); ap.add_argument("--alpha",action="store_true"); ap.add_argument("--index",type=int,default=-1)
    ap.add_argument("--minpos",type=float,default=0.0)
    a=ap.parse_args()
    for gi,line in enumerate(open(a.file)):
        if a.index>=0 and gi!=a.index: continue
        s=line.strip(); A=dec(s); n=len(A); rng=np.random.default_rng(a.seed+gi)
        MI=max_indep(A); I=np.array([[(m>>i)&1 for i in range(n)] for m in MI],float)
        # fractional chromatic number = 1/min_w max_I w(I)
        lp=linprog(np.r_[np.zeros(n),1.0],A_ub=np.c_[I,-np.ones(len(I))],b_ub=np.zeros(len(I)),A_eq=np.r_[np.ones(n),0][None,:],b_eq=[1],bounds=[(0,None)]*(n+1),method="highs")
        chif=1/lp.fun; B=Beta(A); res={}
        cons=list(I) if a.alpha else []
        if a.alpha and lp.fun>0.4+1e-12:
            print(f"{s} n={n} m={int(A.sum()//2)} #MIS={len(MI)} chi_f={chif:.5f} region empty"); continue
        for k in range(a.starts):
            if a.alpha:
                # random vertex-ish point of the polytope
                c=rng.normal(size=n); q=linprog(c,A_ub=I,b_ub=np.full(len(I),0.4),A_eq=np.ones((1,n)),b_eq=[1],bounds=[(0,None)]*n,method="highs")
                w=q.x if k%2 else 0.5*q.x+0.5*lp.x[:n]
                w=np.clip(w,0,None); w/=w.sum()
            else: w=rng.dirichlet(np.full(n,0.3 if k%2 else 1.0))
            b,w=ascend(B,w,cons)
            key=(round(b,7),tuple(np.round(w,4)))
            res[key]=res.get(key,0)+1
        top=sorted(res.items(),reverse=True)[:3]
        print(f"{s} n={n} m={int(A.sum()//2)} #MIS={len(MI)} chi_f={chif:.5f} best={top[0][0][0]:.7f}")
        for (b,w),c in top: print("    ",b,c,[float(x) for x in w])
        sys.stdout.flush()
if __name__=="__main__": main()
