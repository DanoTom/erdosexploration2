# ranks 3- and 4-root types by how much a size-8 pseudo-solution violates them.  usage: oracle8.py pool.pkl part nparts   (needs the data directory a8: genu 8 a8 3 4)
import sys;sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from classes import *
q=pickle.load(open(sys.argv[1],'rb'));b0=q['b0'];y=np.maximum(q['y'],0);y/=y.sum();rng=np.random.default_rng(1);i0,n0=int(sys.argv[2]),int(sys.argv[3])
D,F=loadf(8,'a8');T0=time.time()
def viol(c,budget=25):
    rhs=np.asarray(c.D@y).ravel();sc=np.maximum(np.abs(c.D).max(axis=1).toarray().ravel(),1e-9);r=rhs/sc;X=lpseed(c,b0,rng,250,.4,8*b0,.4,None,8);t0=time.time();pts=X;best=0
    for it in range(40):
        Ph=c.phi(pts)/sc;n=len(pts);A=sp.hstack([sp.csr_matrix(Ph.T),sp.identity(c.nm),-sp.identity(c.nm)]).tocsc();S=linprog(np.r_[np.zeros(n),np.ones(2*c.nm)],A_eq=A,b_eq=r,method='highs')
        if S.x is None: return None
        lam=S.eqlin.marginals;w=(-lam/sc)[c.ids]*c.cf;mu=S.x[:n];act=np.argsort(-mu)[:80];Z=lpseed(c,b0,rng,60,.4,8*b0,.4,w,2.0);Y,V=reprice(c,w,b0,rng,np.vstack([pts[act],Z]),.4,8*b0,.4,1500,8)
        lb=S.fun+c.mass*min(0,V.min());best=max(best,lb);o=np.argsort(V)[:200];o=o[V[o]<-1e-8]
        if not len(o) or S.fun<1e-6 or best>.6*S.fun or time.time()-t0>budget: break
        pts=np.vstack([pts,Y[o]])
    return S.fun,best
nn=lambda p:bin(p).count('1');J=[]
for t in F:
    o=orb(tuple(t.adj));L=sorted(set(o(p) for p in t.pats))
    if t.k==3: J.append((t,ident,'fine'))
    if len(L)<=5: J.append((t,o,'orbits'))
    if t.k==4:
        J.append((t,lambda p:min(nn(p),3),'count3'))
        dg=[bin(a).count('1') for a in t.adj]
        for d in sorted(set(dg)):                      # vertices of degree d in the root graph, counted separately from the rest
            H=[i for i in range(4) if dg[i]==d]
            if len(H)<4: J.append((t,(lambda H:lambda p:(min(sum(p>>i&1 for i in H),2),min(nn(p)-sum(p>>i&1 for i in H),1)))(H),f'deg{d}'))
for j,(t,m,nm) in enumerate(J):
    if j%n0!=i0: continue
    try: c=CType(t,m,name=nm)
    except AssertionError as e: continue
    if c.r>6 or c.r<2: continue
    c.group=None;c.mass=float(np.asarray(c.D[[i for i,(e,s) in enumerate(c.mono) if not e]]@y).sum());v=viol(c)
    if v: print(f'VIOL {v[0]:.3e} lb {v[1]:.3e} mass {c.mass:.4f} k={t.k} adj={list(t.adj)} r={c.r} {nm} {c.labels}',flush=True)
print('done',flush=True)
