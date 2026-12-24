# Coloured run with mixed levels: k=1 moments at size N, k=2 moments at size N-1 lifted to N by averaging.
# usage: run6c.py N dirN dirN-1 b0 budget outpool [inpool]     (inpool may come from another b0: edges are rescaled)
import sys,os,pickle,itertools;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from atomsc import *
def readm(d,N):
    L=[l.split() for l in open(f'{d}/models.txt')]; return [([int(x) for x in q[2]],[[int(q[3+i])>>j&1 for j in range(N)] for i in range(N)]) for q in L]
def canon(c,a,n):
    b=None
    for p in itertools.permutations(range(n)):
        cc=tuple(c[i] for i in p)
        if b is not None and cc>b[0]: continue
        k=(cc,tuple(a[p[i]][p[j]] for i in range(n) for j in range(i)))
        if b is None or k<b: b=k
    return b
def down(dN,dM,N):
    ix={canon(c,a,N-1):i for i,(c,a) in enumerate(readm(dM,N-1))};I=[];J=[];memo={}
    for h,(c,a) in enumerate(readm(dN,N)):
        for z in range(N):
            v=[i for i in range(N) if i!=z];cc=[c[i] for i in v];aa=[[a[i][j] for j in v] for i in v];k=(tuple(cc),tuple(map(tuple,aa)))
            if k not in memo: memo[k]=ix[canon(cc,aa,N-1)]
            I.append(memo[k]);J.append(h)
    return sp.csr_matrix((np.ones(len(I))/N,(I,J)),shape=(len(ix),h+1))
def rescale(t,X,b0,rng,iters=6000):
    """points of another b0: scale edges so that cost(S)=b0, then repair"""
    n=t.n;Y=[]
    for x in X:
        x=x.copy();c=costS(x,n,t.pp,t.rr)
        if c<=0: continue
        x[n:]*=b0/c
        for j,(p,q) in enumerate(t.pairs): x[n+j]=min(x[n+j],x[p]*x[q]*(.5 if p==q else 1))
        c=costS(x,n,t.pp,t.rr);x[n:][t.rr==1]*=b0/max(c,1e-12)
        if feasc(x,n,t.pp,t.F,.4): Y.append(x)
    if not Y: return np.zeros((0,t.dim))
    Z,B,_=manyc(np.array(Y),n,t.pp,t.rr,t.red,t.z0,t.z1,t.F,.4,t.fac,np.zeros(len(t.fac)),b0,iters,int(rng.integers(1<<30)),0); return Z[B>=b0-1e-9]
def loadmix(N,dN,dM):
    if dM=='-': return loadc(N,dN,[1,2])
    D,T1=loadc(N,dN,[1]);_,T2=loadc(N-1,dM,[2],moments_only=True);W=down(dN,dM,N)
    for t in T2: t.D=(t.D@W).tocsr()
    return D,T1+T2
if __name__=='__main__':
    N,dN,dM,b0,bud,out=int(sys.argv[1]),sys.argv[2],sys.argv[3],float(sys.argv[4]),float(sys.argv[5]),sys.argv[6];cap=int(os.environ.get('CAP','500'));per=int(os.environ.get('PER','60'))
    D,types=loadmix(N,dN,dM);rng=np.random.default_rng(int(b0*1e6));print('models',D['m'],'rows',[t.nm for t in types],'loc',D['loc'].shape[0],'eq',D['eq'].shape[0],flush=True)
    if len(sys.argv)>7:
        for fn in sys.argv[7].split(','):
            for t,X in zip(types,pickle.load(open(fn,'rb'))['pts']): t.pts=np.vstack([t.pts,rescale(t,X,b0,rng)])
        for t in types:
            if len(t.pts)>cap: t.pts=t.pts[np.sort(rng.choice(len(t.pts),cap,replace=False))]
    T0=time.time();r,inf=decidec(D,types,b0,rng,budget=bud,log=sys.stdout,cap=cap,per=per,seeds=150)
    pickle.dump(dict(b0=b0,res=r,inf=inf,pts=[t.pts for t in types]),open(out,'wb'));print(f'MIX N={N} b0={b0:.5f} feasible={r}',inf[1:] if not r else '',f't={time.time()-T0:.0f}',flush=True)
