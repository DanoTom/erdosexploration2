# residual of the identity of KKT.md at local maximisers, 12 seeds per graph (about 1.5 minutes)
import sys,time;sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
from check_kkt import *
from scipy.optimize import linprog
T0=time.time();print(list(named()))
for g in named():
    A0=named()[g].astype(float)
    if len(A0)>13: print(g,'skipped, n =',len(A0));continue
    best=[];zero=0
    for seed in range(12):
        if time.time()-T0>105 : break
        rng=np.random.default_rng(seed);A=A0;w=ascent(A,rng.dirichlet(np.ones(len(A))*4),rng);w[w<1e-7]=0;w/=w.sum();s=np.where(w>0)[0];A=A[np.ix_(s,s)];w=w[s];n=len(w);b,Q,d=strategies(A,w,1e-8)
        if b<1e-6: zero+=1;continue
        G,TH,Q=grads(A,w,Q,d,1e-7);J=len(G)
        R=linprog(np.r_[np.zeros(J),np.ones(n)],A_ub=np.vstack([np.c_[G.T,-np.eye(n)],np.c_[-G.T,-np.eye(n)]]),b_ub=np.r_[np.full(n,2*b),np.full(n,-2*b)],A_eq=[np.r_[np.ones(J),np.zeros(n)]],b_eq=[1])
        best.append((round(b,7),n,float(f'{R.fun:.1e}')))
    print(g,'beta=0 runs',zero,'others (beta, support, residual)',sorted(set(best),reverse=True)[:6],flush=True)
