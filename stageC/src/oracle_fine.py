# How much does a surviving pseudo-solution violate each refined type?  L1 misfit of its moments by mixtures of points of K_{b0}.
# usage: oracle_fine.py pool.pkl N dir seconds nproc [spec of the pool: warm start] [indices]      every type is also run without refinement (control: ~0 if it belongs to the run that made the pool)
from fine import *
from scipy.optimize import linprog
bits=lambda p:bin(p).count('1')
def cands(T):
    f=lambda k,adj:next((t for t in T if t.k==k and list(t.adj)==adj),None);o=classes.orb;idn=classes.ident;L=[]
    def add(t,cls,nm,*R):
        if t is not None:
            for r in R: L.append((t,cls,nm,r))
    add(f(1,[0]),idn,'v',[],[(0,1)],[(0,1),(0,0)],[(0,1),(0,0),(1,0)])
    add(f(2,[2,1]),idn,'edge',[],[(0,1),(0,2)],[(1,2),(2,1)],[(0,1),(0,2),(1,2),(2,1)])
    add(f(2,[0,0]),idn,'nonedge',[],[(0,3)],[(0,1),(0,2)],[(1,2),(2,1)],[(0,3),(1,2),(2,1)],[(0,1),(0,2),(0,3)])
    add(f(4,[8,4,2,1]),classes.coarse2k2,'2K2',[],[(1,2)],[(1,1)],[(0,1)],[(0,2)],[(0,1),(0,2)],[(1,1),(0,2)])
    add(f(3,[4,4,3]),o((4,4,3)),'P3',[],[(0,1)],[(0,3)],[(0,4)],[(0,3),(0,1)],[(1,4)])
    add(f(3,[0,0,0]),bits,'3K1',[],[(0,1)],[(0,2)],[(1,2)],[(1,1)],[(0,1),(0,2)])
    return L
def cands2(T):
    """candidates to add to the spec 'all' of fine_run"""
    f=lambda k,adj:next((t for t in T if t.k==k and list(t.adj)==adj),None);o=classes.orb;idn=classes.ident;L=[]
    def add(t,cls,nm,*R):
        if t is not None:
            for r in R: L.append((t,cls,nm,r))
    ke=o((0,4,2));k13=o((8,8,8,7))
    add(f(3,[0,4,2]),ke,'K1+K2',[],[(0,1),(0,2)],[(0,3),(1,2)],[(2,1),(2,2)])
    add(f(4,[0,0,0,0]),bits,'4K1',[],[(0,1),(0,2)],[(1,1),(1,2)])
    add(f(4,[8,8,8,7]),k13,'K13',[],[(0,1),(0,3)])
    add(f(2,[0,0]),idn,'nonedge',[(0,1),(0,2),(0,3)],[(3,0),(1,0),(2,0)],[(0,0),(0,3)])
    add(f(2,[2,1]),idn,'edge',[(0,0),(1,0),(2,0)])
    add(f(3,[4,4,3]),o((4,4,3)),'P3',[(1,1),(0,1)],[(0,4),(0,3)],[(1,4),(1,0)])
    add(f(3,[0,0,0]),bits,'3K1',[(1,1),(1,2)],[(0,3),(0,2)],[(2,1),(1,2)])
    add(f(4,[8,4,2,1]),classes.coarse2k2,'2K2',[(1,1),(1,2)],[(1,1),(0,2)])
    return L
def viol(t,y,b0,rng,sec,warm=None,rlo=None,rhi=.4):
    rlo=rlo or 8*b0;rhs=t.D@y;sc=np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9);r=rhs/sc;t0=time.time();X=t.fresh(b0,rng,600,rlo,rhi)[0]
    if warm is not None: X=np.vstack([X,t.improve(t.extend(warm,t.base),np.zeros(len(t.fac)),b0,rng,rlo,rhi,0)[0]])
    if not len(X): return None
    h=[]
    while True:
        A=sp.hstack([sp.csr_matrix(t.phi(X).T/sc[:,None]),sp.identity(t.nm),-sp.identity(t.nm)]).tocsc();n=len(X);S=linprog(np.r_[np.zeros(n),np.ones(2*t.nm)],A_eq=A,b_eq=r,method='highs')
        if S.x is None: return None
        h.append(S.fun)
        if os.environ.get('TRACE')=='1' and len(h)%4==1: print('     trace',t.name,t.refs,f'{time.time()-t0:.0f}s {S.fun:.2e} pts {n}',flush=True)
        w=(-S.eqlin.marginals/sc)[t.ids];mu=S.x[:n];act=np.argsort(-mu)[:max(1,min(60,(mu>1e-9).sum()))];Y,V=t.improve(X[np.r_[act,rng.integers(n,size=20)]],w,b0,rng,rlo,rhi,8);Y2,V2=t.fresh(b0,rng,60,rlo,rhi,w,8);Y=np.vstack([Y,Y2]);V=np.r_[V,V2]
        g=V<-1e-10
        if not g.any() or S.fun<1e-8 or time.time()-t0>sec: return S.fun,S.fun+min(0,V.min()),n,h[max(0,len(h)-len(h)//3-1)]
        X=np.vstack([X[(mu>1e-10)|(t.phi(X)@(-S.eqlin.marginals/sc)<.05*abs(V.min())+1e-3)],Y[g]])
def job(a):
    i,sec=a;t0,cls,nm,refs=L[i]
    try: t=FType(t0,cls,refs,N,d,1.,nm)
    except AssertionError as e: return f'{nm} {refs} skipped: {e}'
    rng=np.random.default_rng(i);v=viol(t,y,b0,rng,sec,warm.get(nm))
    return f'{nm:8s} {str([(a,b) for a,b in refs]):34s} labels {t.nf} dim {t.dim:3d} monos {t.nm:4d} '+('no point found' if v is None else f'violation {v[0]:.2e} (two thirds of the way {v[3]:.2e}, bound {v[1]:.1e}) pts {v[2]}')
if __name__=='__main__':
    q=pickle.load(open(sys.argv[1],'rb'));b0=q['b0'];N,d,sec,np_=int(sys.argv[2]),sys.argv[3],float(sys.argv[4]),int(sys.argv[5]);D,T=loadf(N,d);y=np.maximum(q['y'],0);y/=y.sum();L=(cands2 if os.environ.get('SET')=='2' else cands)(T);warm={}
    if len(sys.argv)>6 and sys.argv[6]!='-':
        for (_,nm,*_),(X,b) in zip([e for part in SPECS[sys.argv[6]] for e in part[2]],q['pts']): warm[{'2K2/3':'2K2'}.get(nm,nm)]=X[np.random.default_rng(0).permutation(len(X))[:1500]]
    with Pool(np_) as P:
        for s in P.imap_unordered(job,[(i,sec) for i in range(len(L)) if len(sys.argv)<8 or i in list(map(int,sys.argv[7].split(',')))],1): print(s,flush=True)
