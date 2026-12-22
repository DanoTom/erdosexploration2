#!/usr/bin/env python3
"""bb_proto.py -- floating-point PROTOTYPE of the cell certification (guides only).
Cell: polyhedral cone {w>=0, g_a(w)>=0}. Relaxation (dual, moment side):
   max t : <Q_j,Y> >= t (valid strategies j), <g_a g_b^T,Y> >= 0, <J,Y>=1, Y PSD (optional)
A cell closes when the optimum is <= 1/50 (+tolerance for the float prototype).
"""
import sys, time, argparse
import numpy as np, scipy.sparse as sp, clarabel
import highspy
from scipy.optimize import linprog
sys.path.insert(0,'stageB/src')
from explore_max import dec, max_indep

class BB:
    def __init__(s,A,sdp=True,eps=1e-7,verbose=False):
        s.A=A.astype(float); k=s.k=len(A); s.sdp=sdp; s.eps=eps
        m=np.arange(1<<k); s.M=((m[:,None]>>np.arange(k))&1).astype(float)
        s.iu=[(i,j) for i in range(k) for j in range(i,k)]
        s.ii=np.array([i for i,j in s.iu]); s.jj=np.array([j for i,j in s.iu])
        MI=max_indep(A); I=np.array([[(x>>i)&1 for i in range(k)] for x in MI],float)
        s.root=np.vstack([np.eye(k),0.4-I]); s.sc=np.where(s.ii==s.jj,1.0,np.sqrt(2.0))
    def sv(s,G):  # quadratic form w^T G w -> coefficients on Y_ij (i<=j)
        S=G+G.T; r=S[s.ii,s.jj].copy(); r[s.ii==s.jj]/=2; return r
    def lpmax(s,c,G):
        k=s.k
        r=linprog(-c,A_ub=-G,b_ub=np.zeros(len(G)),A_eq=np.ones((1,k)),b_eq=[1],bounds=[(None,None)]*k,method="highs")
        return None if r.status==2 else (-r.fun if r.status==0 else np.inf)
    def Q(s,T,p):
        x=s.M[T]; k=s.k
        G=0.5*s.A*np.outer(x,x); d=s.A[p]*x
        return G+np.outer(0.5-x,d)
    def valid(s,T,p,G,cache):
        x=s.M[T]
        if T not in cache: 
            v=s.lpmax(x-0.5,G); cache[T]=v
        if cache[T] is None or cache[T]>1e-9: return False
        U=T|(1<<p); key=('L',U)
        if key not in cache: cache[key]=s.lpmax(0.5-s.M[U],G)
        return cache[key] is not None and cache[key]<=1e-9
    def relax(s,G,strats):
        k=s.k; m=len(G); N=len(s.iu)
        # products g_a g_b
        a,b=np.triu_indices(m)
        P=G[a][:,:,None]*G[b][:,None,:]   # (np,k,k)
        S=P+P.transpose(0,2,1); R=S[:,s.ii,s.jj]; R[:,s.ii==s.jj]/=2
        n=np.abs(R).max(1); keep=n>1e-12; R=R[keep]/n[keep][:,None]
        R=np.unique(np.round(R,12),axis=0)
        Qs=np.array([s.sv(s.Q(T,p)) for T,p in strats]).reshape(-1,N)
        J=s.sv(np.ones((k,k)))
        if not s.sdp:
            r=linprog(np.r_[np.zeros(N),-1],A_ub=np.vstack([np.c_[-R,np.zeros(len(R))],np.c_[-Qs,np.ones(len(Qs))]]),
               b_ub=np.zeros(len(R)+len(Qs)),A_eq=np.r_[J,0][None,:],b_eq=[1],bounds=[(None,None)]*N+[(None,1)],method="highs")
            if r.status!=0: return (-1,None) if r.status==2 else (1,None)
            y=r.x[:N]; t=-r.fun
        else:
            q=np.r_[np.zeros(N),-1.0]
            # PSD: svec upper triangular column-stacked scaling
            order=[(i,j) for j in range(k) for i in range(j+1)]
            idx={ij:n for n,ij in enumerate(s.iu)}
            rows=np.arange(N); cols=[idx[(i,j)] for i,j in order]; vals=[-1.0 if i==j else -np.sqrt(2) for i,j in order]
            PS=sp.csc_matrix((vals,(rows,cols)),shape=(N,N+1))
            Am=sp.vstack([sp.csc_matrix(np.r_[J,0][None,:]),
                 sp.csc_matrix(np.c_[-R,np.zeros(len(R))]),sp.csc_matrix(np.c_[-Qs,np.ones(len(Qs))]),
                 sp.csc_matrix(np.r_[np.zeros(N),1][None,:]),PS]).tocsc()
            bb=np.r_[1.0,np.zeros(len(R)+len(Qs)),1.0,np.zeros(N)]
            cones=[clarabel.ZeroConeT(1),clarabel.NonnegativeConeT(len(R)+len(Qs)+1),clarabel.PSDTriangleConeT(k)]
            st=clarabel.DefaultSettings(); st.verbose=False
            sol=clarabel.DefaultSolver(sp.csc_matrix((N+1,N+1)),q,Am,bb,cones,st).solve()
            if 'Infeasible' in str(sol.status): return -1,None
            x=np.array(sol.x); y=x[:N]; t=x[-1]
        Y=np.zeros((k,k)); Y[s.ii,s.jj]=y; Y[s.jj,s.ii]=y
        return t,Y
    def rank(s,Y):
        """pseudo-expected value of every (T,p) under Y, feasibility at mean"""
        k=s.k; yb=Y.sum(1); M=s.M
        w=np.clip(yb,0,None); w/=w.sum(); WT=M@w
        MY=M@(Y*s.A); e=0.5*(MY*M).sum(1)
        # sum_{u in T, u~p} (y_u/2 - sum_{v in T} Y_uv)
        MM=M@Y      # (T,u): sum_{v in T} Y_uv
        D=((0.5*yb[None,:]-MM)*M)@s.A
        val=e[:,None]+D
        bad=(M>0)|(WT[:,None]>0.5+1e-9)|(WT[:,None]+w[None,:]<0.5-1e-9)
        val=np.where(bad,np.inf,val)
        return val,w
    def run(s,extra=None,maxcells=2000,tlimit=100,verbose=False):
        root=s.root if extra is None else np.vstack([s.root,extra])
        stack=[(root,0,[])]; ncell=0; closed=0; t0=time.time(); worst=0; maxd=0; stats={}
        while stack:
            G,dep,pool=stack.pop(); ncell+=1; maxd=max(maxd,dep)
            if ncell>maxcells or time.time()-t0>tlimit:
                return dict(done=False,cells=ncell,open=len(stack)+1,time=time.time()-t0,depth=maxd)
            if s.lpmax(np.zeros(s.k),G) is None: closed+=1; stats['empty']=stats.get('empty',0)+1; continue
            cache={}
            strats=[x for x in pool if s.valid(*x,G,cache)]
            final=None
            for it in range(12):
                t,Y=s.relax(G,strats)
                if t<=0.02+s.eps: final='ok'; break
                val,w=s.rank(Y); 
                order=np.argsort(val,axis=None)[:400]
                add=0; first=None
                for o in order:
                    T,p=np.unravel_index(o,val.shape); T=int(T);p=int(p)
                    if val[T,p]>=t-1e-9: break
                    if (T,p) in strats: continue
                    if s.valid(T,p,G,cache): strats.append((T,p)); add+=1
                    elif first is None: first=(T,p)
                    if add>=15: break
                if add==0: break
            if final=='ok': closed+=1; stats['ok']=stats.get('ok',0)+1; continue
            # branch
            if first is None:
                # spatial split along largest covariance direction
                C=Y-np.outer(w,w); ev,U=np.linalg.eigh(C); u=U[:,-1]; h=u-(u@w); stats['spatial']=stats.get('spatial',0)+1
            else:
                T,p=first; x=s.M[T]; c1=cache.get(T); 
                cand=[]
                if c1>1e-9: 
                    lo=s.lpmax(0.5-x,G); cand.append((min(c1,lo),0.5-x))
                xx=s.M[T|(1<<p)]
                c2=s.lpmax(0.5-xx,G)
                if c2>1e-9:
                    lo=s.lpmax(xx-0.5,G); cand.append((min(c2,lo),xx-0.5))
                h=max(cand,key=lambda z:z[0])[1]; stats['valid']=stats.get('valid',0)+1
            if verbose: print(ncell,dep,len(stack),f"t={t:.5f}",len(strats),len(G),first)
            for sg in (1,-1):
                stack.append((s.prune(np.vstack([G,sg*h])),dep+1,strats))
        return dict(done=True,cells=ncell,time=time.time()-t0,depth=maxd,stats=stats)
    def prune(s,G):
        keep=list(range(len(G)))
        for a in range(len(G)-1,-1,-1):
            K=[b for b in keep if b!=a]
            v=s.lpmax(-G[a],G[K])
            if v is not None and v<=1e-10: keep=K
        return G[keep]

if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("g6"); ap.add_argument("--lp",action="store_true"); ap.add_argument("--max",type=int,default=2000); ap.add_argument("--t",type=float,default=100); ap.add_argument("-v",action="store_true")
    a=ap.parse_args(); b=BB(dec(a.g6),sdp=not a.lp)
    print(a.g6,"lp" if a.lp else "sdp",b.run(maxcells=a.max,tlimit=a.t,verbose=a.v),flush=True)
