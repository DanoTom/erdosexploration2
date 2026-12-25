# patterns of a symmetric sum-free set D on a simply laced root system (forms = roots mod +-1), up to the lattice automorphisms
import numpy as np,itertools
def roots(name):
    t,n=name[0],int(name[1:])
    if t=='A': R=[tuple((k==i)-(k==j) for k in range(n+1)) for i in range(n+1) for j in range(n+1) if i!=j]
    elif t=='D': R=[tuple(a*(k==i)+b*(k==j) for k in range(n)) for i in range(n) for j in range(i+1,n) for a in(1,-1) for b in(1,-1)]
    elif t=='B': R=[tuple(a*(k==i) for k in range(n)) for i in range(n) for a in(1,-1)]+[tuple(a*(k==i)+b*(k==j) for k in range(n)) for i in range(n) for j in range(i+1,n) for a in(1,-1) for b in(1,-1)]
    elif t=='F': R=[tuple(2*a*(k==i) for k in range(4)) for i in range(4) for a in(1,-1)]+[tuple(2*(a*(k==i)+b*(k==j)) for k in range(4)) for i in range(4) for j in range(i+1,4) for a in(1,-1) for b in(1,-1)]+list(itertools.product((1,-1),repeat=4))
    elif name=='E6':
        R=[]; E8=[tuple(2*(a*(k==i)+b*(k==j)) for k in range(8)) for i in range(8) for j in range(i+1,8) for a in(1,-1) for b in(1,-1)]+[s for s in itertools.product((1,-1),repeat=8) if s.count(-1)%2==0]
        R=[r for r in E8 if r[5]==r[6] and r[6]==r[7]]   # orthogonal to an A2 (scaled by 2)
        R=[r for r in R]
    return R
class RS:
    def __init__(s,name):
        s.name=name;R=roots(name);s.F=[r for r in R if next(x for x in r if x)>0];s.ix={}
        for i,r in enumerate(s.F): s.ix[r]=i;s.ix[tuple(-x for x in r)]=i
        s.m=len(s.F);s.V=np.array(s.F);G=s.V@s.V.T;s.nn=G[0,0]
        s.tri=sorted({tuple(sorted((i,j,s.ix[tuple(s.V[i]+e*s.V[j])]))) for i in range(s.m) for j in range(i) for e in(1,-1) if tuple(s.V[i]+e*s.V[j]) in s.ix})
        gens=[tuple(s.ix[tuple(s.V[j]-(2*G[i,j]//G[i,i])*s.V[i])] for j in range(s.m)) for i in range(s.m)]
        if name[0]=='D': gens.append(tuple(s.ix[tuple([-r[0]]+list(r[1:]))] for r in s.F))
        if name=='D4': # triality-type element: orthogonal map H/2 with H Hadamard, preserves D4
            H=np.array([[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]);gens.append(tuple(s.ix[tuple(int(x) for x in (H@r)//2)] for r in s.V))
        s.gens=sorted(set(gens));s.rank=np.linalg.matrix_rank(s.V)
    def group(s):
        e=tuple(range(s.m));S={e};fr=[e]
        while fr:
            nf=[]
            for g in fr:
                for h in s.gens:
                    k=tuple(h[x] for x in g)
                    if k not in S: S.add(k);nf.append(k)
            fr=nf
        return sorted(S)
    def patterns(s):
        by=[[] for _ in range(s.m)]
        for t in s.tri: by[t[2]].append((1<<t[0])|(1<<t[1]))
        L=np.array([0],dtype=np.int64)
        for i in range(s.m):
            ok=np.ones(len(L),bool)
            for b in by[i]: ok&=(L&b)!=b
            L=np.concatenate([L,L[ok]|(1<<i)])
        return np.sort(L)
    def orbits(s,P):
        # label = min over union-find with generators
        lab=np.arange(len(P));imgs=[]
        for g in s.gens:
            Q=np.zeros_like(P)
            for i in range(s.m): Q|=((P>>i)&1)<<g[i]
            imgs.append(np.searchsorted(P,Q))
        while True:
            old=lab
            for q in imgs: lab=np.minimum(lab,lab[q]);np.minimum.at(lab,q,lab.copy())
            if (lab==old).all(): break
        u,inv,c=np.unique(lab,return_inverse=True,return_counts=True);return inv,c
if __name__=='__main__':
    import sys,time
    for nm in sys.argv[1:]:
        t=time.time();r=RS(nm);P=r.patterns();inv,c=r.orbits(P);print(nm,'rank',r.rank,'forms',r.m,'triples',len(r.tri),'sum-free patterns',len(P),'orbits',len(c),f'{time.time()-t:.1f}s',flush=True)
