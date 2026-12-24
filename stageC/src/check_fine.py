# Validation of fine.py on weighted graphs: exact moments = averages of phi(z) over root tuples; z satisfies every constraint; no label half beats beta(F,w).
# usage: check_fine.py N dir
from fine import *
from exact_graph import Exact; from ceiling import named; from check_kkt import ascent,strategies; from itertools import product
bits=lambda p:bin(p).count('1')
def atom(t,A,w,R,cls):
    n=len(w);lab=np.array([t.labels.index(cls(sum(int(A[v,R[i]])<<i for i in range(t.k)))) for v in range(n)]);W=np.array([(lab==c)*w for c in range(t.r)]);I=np.array([(lab==c)*1. for c in range(t.r)]);dg=A@W.T;z=np.zeros(t.dim);Aw=A*np.outer(w,w)
    for p,i in t.V.items():
        if len(p)==1: z[i]=W[p[0]].sum()
        elif len(p)==2: z[i]=W[p[0]]@A@W[p[1]]
        elif len(p)==3: z[i]=(W[p[1]]*dg[:,p[0]]*dg[:,p[2]]).sum()
        else: z[i]=(W[p[1]]*dg[:,p[0]])@A@(W[p[2]]*dg[:,p[3]])
    return z
def tests(T): 
    f=lambda k,adj:next(t for t in T if t.k==k and list(t.adj)==adj)
    return [(f(1,[0]),lambda p:p,[(0,1)],'v|0:1'),(f(1,[0]),lambda p:p,[(0,1),(0,0),(1,0)],'v|all'),(f(2,[2,1]),lambda p:p,[(0,1),(0,2)],'edge|0:1,0:2'),(f(2,[0,0]),lambda p:p,[(0,3),(1,2),(2,1)],'nonedge|0:3,1:2,2:1')]
if __name__=='__main__':
    N,d=int(sys.argv[1]),sys.argv[2];D,T=loadf(N,d);X=Exact(N,d);TT=tests(T);rng=np.random.default_rng(0)
    for g in ('C5','Petersen','G3(Mobius8)','G4','Grotzsch','C13_1_5'):
        A=named()[g].astype(float)
        for wt in ('uniform','random'):
            w=np.full(len(A),1/len(A)) if wt=='uniform' else rng.dirichlet(np.ones(len(A))*30)
            if wt=='random' and len(A)>9: continue
            b=strategies(A,w,1e-8)[0];rho=w@A@w;al=max((A@w).max(),0);y=X.y(A,w)
            for t0,cls,refs,nm in TT:
                t=FType(t0,cls,refs,N,d,1.,nm);acc=np.zeros(t.nm);mb=9;mc=9;lo=9
                t.al=max(.4,al+1e-12)
                for R in product(range(len(w)),repeat=t.k):
                    if any(int(A[R[i],R[j]])!=(t.adj[i]>>j&1) for i in range(t.k) for j in range(i)): continue
                    z=atom(t,A,w,R,cls);acc+=np.prod(w[list(R)])*t.phi(z[None])[0];mc=min(mc,t.cons(z,rho-1e-9,rho+1e-9,0)[1][:].min() if al<=.4 else 9);mb=min(mb,t.beta(z)-b)
                    if R==R: M,E,JM,JE=t.maps(z);h=1e-6;dz=rng.normal(size=t.dim)*z;M2,E2,_,_=t.maps(z+h*dz);lo=min(lo,-np.abs((E2-E)/h-JE@dz).max()-np.abs((M2-M)/h-JM@dz).max())
                print(f'{g:12s} {wt:8s} beta {b:.5f} maxdeg {al:.3f} {nm:22s} dim {t.dim} monos {t.nm} moment error {np.abs(acc-t.D@y).max():.1e} min constraint slack {mc:.1e} best label half - beta {mb:.2e} jacobian err {-lo:.1e}',flush=True)
    # negative control: an illegal normalisation (degrees divided by .2 although they reach .4) must produce fake halves cheaper than beta
    A=named()['C5'].astype(float);w=np.full(5,.2);b=strategies(A,w,1e-8)[0];worst=9
    for t0,cls,refs,nm in TT:
        t=FType(t0,cls,refs,N,d,1.,nm);t.al=.2
        for R in product(range(5),repeat=t.k):
            if all(int(A[R[i],R[j]])==(t.adj[i]>>j&1) for i in range(t.k) for j in range(i)): worst=min(worst,t.beta(atom(t,A,w,R,cls))-b)
    print(f'negative control: best fake half - beta = {worst:.2e}  ->','caught' if worst<-1e-6 else 'NOT CAUGHT')
