# laws of D on an arbitrary finite set of integer forms (mod +-1), with a symmetry group; everything below is linear in the law
import numpy as np,itertools
def norm(v):
    v=tuple(int(x) for x in v);f=next(x for x in v if x);return v if f>0 else tuple(-x for x in v)
class Law:
    def __init__(s,forms,gens=()):
        s.F=[];
        for v in forms:
            v=norm(v)
            if v not in s.F: s.F.append(v)
        s.ix={v:i for i,v in enumerate(s.F)};m=s.m=len(s.F);tri=set()
        for i in range(m):
            for j in range(i,m):
                for e in (1,-1):
                    w=tuple(a+e*b for a,b in zip(s.F[i],s.F[j]))
                    if any(w) and norm(w) in s.ix: tri.add(tuple(sorted({i,j,s.ix[norm(w)]})))
        s.tri=sorted(t for t in tri if not any(set(u)<set(t) for u in tri));by=[[] for _ in range(m)]
        for t in s.tri: by[max(t)].append(sum(1<<i for i in t if i!=max(t)))
        P=np.array([0],dtype=np.int64)
        for i in range(m):
            ok=np.ones(len(P),bool)
            for b in by[i]: ok&=(P&b)!=b
            P=np.concatenate([P,P[ok]|(1<<i)])
        s.P=np.sort(P);s.gens=[np.array(g) for g in gens];lab=np.arange(len(P));im=[]
        for g in s.gens: # g: matrix acting on column vectors of coefficients
            Q=np.zeros_like(P)
            for i,v in enumerate(s.F): Q|=((s.P>>i)&1)<<s.ix[norm(g@np.array(v))]
            im.append(np.searchsorted(s.P,Q))
        while im:
            old=lab
            for q in im: lab=np.minimum(lab,lab[q]);l2=lab.copy();np.minimum.at(l2,q,lab);lab=l2
            if (lab==old).all(): break
        u,s.orb,s.osz=np.unique(lab,return_inverse=True,return_counts=True);s.no=len(u);s.w=1/s.osz[s.orb]
    def bits(s,forms):
        x=np.zeros(len(s.P),np.int64)
        for j,v in enumerate(forms): x|=((s.P>>s.ix[norm(v)])&1)<<j
        return x
    def cross(s,f1,f2,ind=None):
        "sparse coefficients: list (i=pattern on f1, j=pattern on f2, orbit, weight), only patterns with ind in D"
        a=s.bits(f1);b=s.bits(f2);w=s.w.copy()
        if ind is not None: k=((s.P>>s.ix[norm(ind)])&1).astype(bool);a,b,w,o=a[k],b[k],w[k],s.orb[k]
        else: o=s.orb
        return a,b,o,w
def true_law(L,md,D,rank,seed=0,N=400000):
    n=int(np.prod(md));el=np.array(list(itertools.product(*map(range,md))));w=np.ones(len(md),int)
    for i in range(len(md)-2,-1,-1): w[i]=w[i+1]*md[i+1]
    inD=np.zeros(n,np.int64);inD[[int(np.dot(d,w)) for d in D]]=1;tot=n**rank
    X=np.array(np.unravel_index(np.arange(tot),(n,)*rank)).T if tot<=4000000 else np.random.default_rng(seed).integers(n,size=(N,rank))
    x=el[X];pat=np.zeros(len(X),np.int64)
    for i,v in enumerate(L.F): pat|=inD[(np.tensordot(x,np.array(v),axes=(1,0))%np.array(md))@w]<<i
    q=np.searchsorted(L.P,pat);assert (L.P[q]==pat).all();return np.bincount(L.orb[q],minlength=L.no)/len(X)
R2=lambda x:[(1,0,0)]+[tuple(v) for v in ()]
