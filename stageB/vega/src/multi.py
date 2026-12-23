"""multi.py : all pentagon types that touch a cell near a base point, and the exact integer forms vanishing on all of them"""
import numpy as np, itertools, random
from scipy.optimize import least_squares
import face
from flint import fmpz_mat, fmpq_mat, fmpq
n,K,P,F=face.n,face.K,face.P,face.F
def alltypes(om,big=2e-2,small=1e-7,forced=None):
    """types whose support contains every big block, and some of the small ones"""
    B=[b for b in range(n) if om[b]>big]; S=[b for b in range(n) if small<om[b]<=big] if forced is None else forced; res=[]; seen=set()
    for r in range(len(S)+1):
        for sub in itertools.combinations(S,r):
            o=np.zeros(n); o[B]=om[B]
            for b in sub: o[b]=1e-3
            for sup in face.types(o,1e-6):
                k=repr(sorted((b,tuple(c)) for b,c in sup.items()))
                if k not in seen: seen.add(k); res.append(sup)
    return res
def touch(sup,om,G,tries=6,tol=1e-8,seed=1):
    """point of the type inside the cell, near om (least squares on the violated forms); None if not found"""
    ks=[(b,c) for b in sup for c in sup[b]]; Gn=G/np.abs(G).max(1)[:,None]; R=np.random.default_rng(seed); best=None
    dead=[j for i,(p,q) in enumerate(P) for j in (n+2*i,n+2*i+1) if (p if j==n+2*i else q) not in sup]
    def full(t):                       # mean degrees of a block of mass 0 are free: choose them equal to om
        x=dict(zip(ks,t*t)); cl=[sum(v for (b,c),v in x.items() if c==d) for d in range(5)]; x={k_:v/max(cl[k_[1]],1e-300) for k_,v in x.items()}; w=np.array([float(a) for a in face.model(sup,x)]); w[dead]=np.maximum(om[dead],0); return x,w
    for q in range(tries):
        t0=np.sqrt([max(om[b],1e-6)/len(sup[b])*(1 if q==0 else R.uniform(.2,2)) for b,c in ks]); s=least_squares(lambda t: np.concatenate([np.minimum(Gn@full(t)[1],0)*1.,1e-7*(full(t)[1]-om)]),t0,max_nfev=80,xtol=1e-15,ftol=1e-15,gtol=1e-15); x,w=full(s.x); v=-min((Gn@w).min(),0)
        if best is None or v<best[0]: best=(v,x,w)
        if v<tol: return best
    return best
def common(sups):
    """integer basis (LLL) of the forms that vanish on all points of all the types"""
    rows=[]
    for sup,dead in sups:
        R=random.Random(1)
        for _ in range(30):
            x={(b,c):R.randint(1,97) for b in sup for c in sup[b]}
            for d in range(5):
                t=sum(v for (b,c),v in x.items() if c==d)
                for kc in x:
                    if kc[1]==d: x[kc]=fmpq(x[kc],t)
            rows.append([fmpq(v) if not isinstance(v,fmpq) else v for v in face.model(sup,x)])
        rows+=[[fmpq(int(i==j)) for i in range(K)] for j in dead]
    M,rk=fmpq_mat(rows).rref(); piv=[next(c for c in range(K) if M[i,c]!=0) for i in range(rk)]; N=[]
    for f in range(K):
        if f in piv: continue
        v=[fmpq(0)]*K; v[f]=fmpq(1)
        for i,c in enumerate(piv): v[c]=-M[i,f]
        D=1
        for a in v: D=D*int(a.q)//int(np.gcd.reduce([D,int(a.q)])) if a.q!=1 else D
        N.append([int((a*D).p) for a in v])
    if not N: return N
    N=fmpz_mat(N).lll(); return [[int(N[i,j]) for j in range(K)] for i in range(N.nrows())]
