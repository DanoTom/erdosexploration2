import sys, time, math, numpy as np, scipy.sparse as sp, clarabel
from math import comb, factorial
def load(N,d):
    M=[l.split() for l in open(f'{d}/models.txt')]; m=len(M)
    rr=np.array([int(x[0]) for x in M]); D=dict(m=m,N=N,models=M,beta=0.5*rr/comb(N,2))
    for k in ('eq','loc','ind'):
        t=np.fromfile(f'{d}/{k}.bin',dtype=np.int32).reshape(-1,3); D[k]=sp.csr_matrix((t[:,2].astype(float),(t[:,0],t[:,1])),shape=(t[:,0].max()+1,m))
    out=[];raw=np.fromfile(f'{d}/psd.bin',dtype=np.int32).reshape(-1,4);o=0
    for l in open(f'{d}/psd.txt'):
        k,n,c=map(int,l.split()); out.append((k,n,raw[o:o+c]));o+=c
    D['psd']=out
    out=[];raw=np.fromfile(f'{d}/strat.bin',dtype=np.int32).reshape(-1,4);o=0
    for l in open(f'{d}/strat.txt'):
        k,P,c=map(int,l.split()); out.append((k,P,raw[o:o+c]));o+=c
    D['strat']=out
    return D
class Strat:
    """sum over orderings of  1/2*( 2 s1*t_a  + s1*s2*t_a*t_b )   (cost change of the exchange, >=0)"""
    def __init__(s,k,P,raw,m,N):
        s.k,s.P,s.m=k,P,m; s.a,s.b,s.h,s.c=raw[:,0],raw[:,1],raw[:,2],raw[:,3]/factorial(N); s.n=P*P
        s.vars=np.unique(np.r_[s.a,s.b[s.b>=0]])
        s.lin=s.b<0
    def row(s,t):
        tt=np.where(s.lin,1.0,t[s.b]); return np.bincount(s.h,0.5*s.c*t[s.a]*tt,minlength=s.m)
    def sep(s,y,rng,starts=20,grid=16):
        v=s.vars; n=len(v); pos=-np.ones(s.n+1,int); pos[v]=np.arange(n)
        w=0.5*s.c*y[s.h]; L=np.bincount(pos[s.a[s.lin]],w[s.lin],minlength=n)
        q=~s.lin; Q=np.zeros((n,n)); np.add.at(Q,(pos[s.a[q]],pos[s.b[q]]),w[q]); Q=(Q+Q.T)/2
        res=[]
        for it in range(starts):
            t=rng.uniform(0,2,n)*(rng.random(n)<rng.random()); 
            if it==0:t[:]=0
            if it==1:t[:]=2
            g=L+2*Q@t
            for sweep in range(60):
                ch=0
                for i in rng.permutation(n):
                    # f(t+d e_i)= g_i d + Q_ii d^2
                    lo,hi=-t[i],2-t[i]; c=[lo,hi]
                    if Q[i,i]>1e-15: c.append(min(max(-g[i]/(2*Q[i,i]),lo),hi))
                    f=[g[i]*d+Q[i,i]*d*d for d in c]; j=int(np.argmin(f))
                    if f[j]<-1e-13: t[i]+=c[j]; g+=2*Q[i]*c[j]; ch-=f[j]
                if ch<1e-10:break
            tr=np.round(t*grid)/grid; val=L@tr+tr@Q@tr; res.append((val,tuple(tr)))
        res=sorted(set(res)); out=[]
        for val,tr in res[:4]:
            t=np.zeros(s.n); t[v]=tr; out.append((val,t))
        return out
def solve(D,rows,use=('eq','loc','ind'),verbose=False,extra=None):
    m=D['m']; A=[];b=[];cones=[]
    z=[sp.csr_matrix(np.ones((1,m)))]; bz=[1.0]
    if 'eq' in use: z.append(D['eq']); bz+= [0.0]*D['eq'].shape[0]
    A.append(sp.vstack(z)); b+=bz; cones.append(clarabel.ZeroConeT(len(bz)))
    nn=[-sp.identity(m,format='csr')]
    for k in ('loc','ind'):
        if k in use: nn.append(-D[k]/max(1,abs(D[k]).max())*4)
    if len(rows): 
        R=np.array(rows); R=R/np.abs(R).max(axis=1,keepdims=True); nn.append(sp.csr_matrix(-R))
    if extra is not None: nn.append(extra[0])
    X=sp.vstack(nn); A.append(X); bb=np.zeros(X.shape[0]); 
    if extra is not None: bb[-len(extra[1]):]=extra[1]
    b+=list(bb); cones.append(clarabel.NonnegativeConeT(X.shape[0]))
    r2=math.sqrt(2); 
    for k,n,t in D['psd']:
        i,j,h,v=t.T; mx=v.max(); val=np.where(i==j,1.0,r2)*v/mx
        idx=j*(j+1)//2+i; A.append(sp.csr_matrix((-val,(idx,h)),shape=(n*(n+1)//2,m))); b+=[0.0]*(n*(n+1)//2); cones.append(clarabel.PSDTriangleConeT(n))
    A=sp.vstack(A).tocsc(); s=clarabel.DefaultSettings(); s.verbose=verbose; s.tol_gap_abs=s.tol_gap_rel=1e-8; s.tol_feas=1e-8; s.max_iter=100
    sol=clarabel.DefaultSolver(sp.csc_matrix((m,m)),-D['beta'],A,np.array(b),cones,s).solve()
    return -sol.obj_val,np.array(sol.x),sol
def run(N,d,rounds=30,use=('eq','loc','ind'),tol=1e-6):
    D=load(N,d); S=[Strat(k,P,r,D['m'],N) for k,P,r in D['strat'] if len(r)]; rng=np.random.default_rng(1); rows=[];meta=[]
    for it in range(rounds):
        t0=time.time(); v,y,sol=solve(D,rows,use); t1=time.time(); add=0;worst=0
        for si,s in enumerate(S):
            for val,t in s.sep(y,rng):
                worst=min(worst,val)
                if val<-tol: rows.append(s.row(t)); meta.append((si,t)); add+=1
        print(f'it {it} bound {v:.7f} status {sol.status} solve {t1-t0:.1f}s sep {time.time()-t1:.1f}s worst {worst:.2e} rows {len(rows)}',flush=True)
        if not add:break
    return D,S,rows,meta,y,v
if __name__=='__main__':
    N=int(sys.argv[1]); run(N,sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 30)
