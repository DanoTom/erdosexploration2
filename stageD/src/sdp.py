import sys,os,time,pickle,math,itertools,numpy as np,scipy.sparse as sp,clarabel
from law import *
from harm import S as SETS,sym
from scipy.optimize import linprog
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
def V(*c): return np.array(c)
def majorants(seed=0,N=400,dirs=None):
    "vectors c with c0+c1 cos+c2 cos2+c3 cos3 >= 1-phi/pi on [0,pi] (checked on a fine grid and lifted)"
    ph=np.linspace(0,np.pi,181);fine=np.linspace(0,np.pi,20001);B=lambda p:np.vstack([np.cos(k*p) for k in range(4)]);rng=np.random.default_rng(seed);out=[]
    for _ in range(N):
        k=rng.integers(1,4);at=np.pi*rng.choice([rng.uniform(.5,1),rng.uniform(.6,1),rng.uniform(0,1)],size=1) if k==1 else np.pi*rng.uniform(.35,1,size=k);w=rng.dirichlet(np.ones(k));m=(w*B(at)).sum(1)
        r=linprog(m,A_ub=-B(ph).T,b_ub=-(1-ph/np.pi),bounds=[(-3,3)]*4,method='highs')
        if r.status==0:
            c=r.x.copy();c[0]+=max(0,(1-fine/np.pi-c@B(fine)).max())+1e-7
            if not any(np.abs(c-o).max()<.02 for o in out): out.append(c)
    return out
class Model:
    def __init__(s): s.laws=[];s.off=[0];s.eq=[];s.psd=[];s.names=[]
    def add(s,L): s.laws.append(L);s.off.append(s.off[-1]+L.no);return len(s.laws)-1
    def marg(s,i,f1,j,f2,tag=''):
        "equality of the marginals of law i on forms f1 and law j on forms f2 (corresponding under a linear isomorphism)"
        A,B=s.laws[i],s.laws[j];a=A.bits(f1);b=B.bits(f2);n=1<<len(f1)
        u=np.unique(np.r_[a,b]);ia=np.searchsorted(u,a);ib=np.searchsorted(u,b)
        M=sp.csr_matrix((np.r_[A.w,-B.w],(np.r_[ia,ib],np.r_[A.orb+s.off[i],B.orb+s.off[j]])),shape=(len(u),s.off[-1] if False else 10**7));s.eq.append((M,np.zeros(len(u))))
    def block(s,terms,root,name):
        """PSD block(s): terms = [(law index, f1, f2, indicator form or None, coef)], all with the same abstract pattern list; root = number of leading root forms (block diagonal in their pattern)"""
        T=[];pats=set()
        for i,f1,f2,ind,c in terms:
            a,b,o,w=s.laws[i].cross(f1,f2,ind);T.append((a,b,o+s.off[i],w*c));pats|=set(np.unique(a))|set(np.unique(b))
        pats=np.array(sorted(pats));mk=(1<<root)-1
        for tau in np.unique(pats&mk):
            p=pats[(pats&mk)==tau];n=len(p);I=[];J=[];O=[];W=[]
            for a,b,o,w in T:
                k=(a&mk)==tau;ia=np.searchsorted(p,a[k]);ib=np.searchsorted(p,b[k]);assert (b[k]&mk==tau).all()
                I.append(np.r_[ia,ib]);J.append(np.r_[ib,ia]);O.append(np.r_[o[k],o[k]]);W.append(np.r_[w[k],w[k]]/2)
            s.psd.append((name,int(tau),p,np.concatenate(I),np.concatenate(J),np.concatenate(O),np.concatenate(W)))
    def eig(s,z):
        r={}
        for name,tau,p,I,J,O,W in s.psd: M=np.zeros((len(p),)*2);np.add.at(M,(I,J),W*z[O]);r[name]=min(r.get(name,9),np.linalg.eigvalsh(M)[0])
        return r
    def eqres(s,z): return max(np.abs(M[:,:len(z)]@z-b).max() for M,b in s.eq)
    def solve(s,lin,slack=lambda n:n.startswith('T'),verbose=False,tol=1e-8,maxtime=100,keep=None):
        "min delta; lin = [(row vector, rhs)] extra equalities; localizer blocks get + delta*I/len"
        nz=s.off[-1];A=[];b=[];cones=[]
        E=[M[:,:nz] for M,_ in s.eq]+[sp.csr_matrix(r) for r,_ in lin]+[sp.csr_matrix((np.ones(L.no),(np.zeros(L.no,int),np.arange(s.off[i],s.off[i+1]))),shape=(1,nz)) for i,L in enumerate(s.laws)];be=np.concatenate([x for _,x in s.eq]+[[v] for _,v in lin]+[[1.]]*len(s.laws)) if s.eq else np.r_[[v for _,v in lin],[1.]*len(s.laws)]
        E=sp.vstack(E).tocsr();# drop dependent rows: exact duplicates only; clarabel's regularisation copes with the rest
        E=sp.hstack([E,sp.csr_matrix((E.shape[0],1))]);A.append(E);b.append(be);cones.append(clarabel.ZeroConeT(E.shape[0]))
        A.append(sp.hstack([-sp.identity(nz),sp.csr_matrix((nz,1))]));b.append(np.zeros(nz));cones.append(clarabel.NonnegativeConeT(nz))
        for name,tau,p,I,J,O,W in s.psd:
            n=len(p);k=I<=J;row=J[k]*(J[k]+1)//2+I[k];sc=np.where(I[k]==J[k],1.,math.sqrt(2));m=n*(n+1)//2
            M=sp.csr_matrix((-W[k]*sc,(row,O[k])),shape=(m,nz));dg=np.array([j*(j+1)//2+j for j in range(n)]);D=sp.csr_matrix((-np.full(n,1. if slack(name) else 0.),(dg,np.zeros(n,int))),shape=(m,1))
            A.append(sp.hstack([M,D]));b.append(np.zeros(m));cones.append(clarabel.PSDTriangleConeT(n))
        A=sp.vstack(A).tocsc();b=np.concatenate(b);q=np.zeros(nz+1);q[-1]=1.
        st=clarabel.DefaultSettings();st.verbose=verbose;st.time_limit=maxtime;st.tol_gap_abs=st.tol_gap_rel=st.tol_feas=tol
        sol=clarabel.DefaultSolver(sp.csc_matrix((nz+1,nz+1)),q,A,b,cones,st).solve();return str(sol.status),sol.x[-1] if len(sol.x) else None,sol.obj_val_dual,np.array(sol.x[:-1]),np.array(sol.z),sol.solve_time
a,x,s_=V(1,0,0),V(0,1,0),V(0,0,1)
def fam(kind,a,v):
    F=[v,v+a,v-a]
    if kind in('mid','rich'): F+=[2*v,v+2*a,v-2*a]
    if kind=='rich': F+=[2*v+a,2*v-a]
    return F
def build(kind,ext=1,t=.08,d=None,maj=None,b3=True):
    m=Model();roots=[a]+([2*a] if kind!='simple' else []);Y=[]
    for k in (1,2,3):
        y=x+k*s_;F=roots+fam(kind,a,x)+fam(kind,a,y)+[s_]
        if ext>=1: F+=[x+j*s_ for j in range(1,k)]+([x+y] if k==1 else [])
        if ext>=2: F+=[s_+a,s_-a]
        if ext>=3: F+=[x+j*s_+e*a for j in range(1,k) for e in(1,-1)]+[2*s_]
        L=Law(F,[np.diag([-1,1,1]),np.array([[1,0,0],[0,1,0],[0,k,-1]])]);Y.append(m.add(L))
    # rank-2 consistency: for every primitive pair (u,v) of forms, compare with a universal rank-2 law
    U=Law([V(1,0),V(0,1),V(1,1),V(1,-1),V(2,0),V(0,2),V(2,1),V(2,-1),V(1,2),V(1,-2)],[np.array([[0,1],[1,0]]),np.diag([-1,1])]);iu=m.add(U);seen=set()
    for i in Y:
        L=m.laws[i]
        for u in L.F:
            for v in L.F:
                C=np.cross(u,v);g=np.gcd.reduce(np.abs(C))
                if g!=1: continue
                for e in (1,-1):
                    f1=[];f2=[]
                    for c in U.F:
                        w=c[0]*np.array(u)+e*c[1]*np.array(v)
                        if norm(w) in L.ix: f1.append(tuple(w));f2.append(c)
                    if len(f1)<3: continue
                    key=(i,frozenset(norm(w) for w in f1))
                    if key in seen: continue
                    seen.add(key);m.marg(i,f1,iu,f2)
    # Cauchy-Schwarz in Y1: x,y independent given a; same for the other independent triples (u; v,v')
    L=m.laws[Y[0]];sn=set()
    for u in L.F:
        for v in L.F:
            for w in L.F:
                for e in (1,-1):
                    U_,V_,W_=map(np.array,(u,v,w));W_=e*W_
                    if tuple(v)>=tuple(w) or abs(round(np.linalg.det(np.array([U_,V_,W_]))))!=1: continue
                    R=[c for c in ((1,0),(2,0)) if norm(c[0]*U_) in L.ix];f=[c for c in ((0,1),(1,1),(-1,1),(0,2),(2,1),(-2,1),(1,2),(-1,2)) if norm(c[0]*U_+c[1]*V_) in L.ix and norm(c[0]*U_+c[1]*W_) in L.ix]
                    if len(f)<2: continue
                    f1=[tuple(c[0]*U_+c[1]*V_) for c in R+f];f2=[tuple(c[0]*U_+c[1]*W_) for c in R+f];key=frozenset([tuple(norm(q) for q in f1),tuple(norm(q) for q in f2)])
                    if key in sn: continue
                    sn.add(key);m.block([(Y[0],f1,f2,None,1.)],len(R),f'C{len(sn)}')
    m.Y=Y;m.iu=iu;m.kind=kind;m.roots=roots;return m
def localize(m,d,t,maj):
    m.psd=[p for p in m.psd if not p[0].startswith('T')];F=lambda v:[tuple(q) for q in m.roots+fam(m.kind,a,v)]
    for q,c in enumerate(maj):
        T=[(m.Y[k-1],F(x),F(x+k*s_),tuple(s_),float(c[k])) for k in (1,2,3)]+[(m.Y[0],F(x),F(x),None,float(c[0]*d-t))];m.block(T,len(m.roots),f'T{q}')
def dens(m):
    L=m.laws[m.iu];r=np.zeros(m.off[-1]);np.add.at(r,L.orb+m.off[m.iu],L.w*((L.P>>L.ix[(1,0)])&1));return r
