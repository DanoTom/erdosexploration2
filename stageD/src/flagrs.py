# flag-type constraints for sum-free sets in finite abelian groups, on a root lattice L.  z = law of the orbit of the pattern of D under a uniform random hom L->Gamma
import numpy as np,itertools,math,pickle,os,time
from rs import RS
def snf_unit(M):
    "True if the row lattice of the integer matrix M is a direct summand (all invariant factors 1)"
    M=[list(map(int,r)) for r in M];r=0;nc=len(M[0]);cols=list(range(nc))
    while True:
        best=None
        for i in range(r,len(M)):
            for j in range(r,nc):
                if M[i][j] and (best is None or abs(M[i][j])<abs(M[best[0]][best[1]])): best=(i,j)
        if best is None: return True
        i,j=best;M[r],M[i]=M[i],M[r]
        for row in M: row[r],row[j]=row[j],row[r]
        while True:
            p=M[r][r];done=True
            for i in range(r+1,len(M)):
                q=M[i][r]//p
                if q or M[i][r]:
                    M[i]=[a-q*b for a,b in zip(M[i],M[r])]
                    if M[i][r]: M[r],M[i]=M[i],M[r];done=False;break
            if not done: continue
            for j in range(r+1,nc):
                q=M[r][j]//p
                if M[r][j]:
                    for row in M: row[j]-=q*row[r]
                    if M[r][j]:
                        for row in M: row[r],row[j]=row[j],row[r]
                        done=False;break
            if done: break
        if abs(M[r][r])!=1: 
            # minimal pivot need not divide the rest, but a nonunit gcd in this row/col elimination may still hide a unit elsewhere: check by determinant gcd
            return None
        r+=1
        if r==len(M) or r==nc: return True
def summand(M,rk):
    x=snf_unit(M)
    if x is not None: return x
    g=0
    B=[list(map(int,r)) for r in M];n=len(B[0])
    for rows in itertools.combinations(range(len(B)),rk):
        for cs in itertools.combinations(range(n),rk):
            g=math.gcd(g,int(round(np.linalg.det(np.array([[B[i][j] for j in cs] for i in rows])))))
            if g==1: return True
    return g==1
class Sys:
    def __init__(s,name):
        r=s.r=RS(name);m=s.m=r.m;V=r.V;s.V=V
        # simple-root coordinates
        rk=r.rank;B=None
        for c in itertools.combinations(range(m),rk):
            M=V[list(c)]
            if np.linalg.matrix_rank(M)==rk:
                X=np.linalg.lstsq(M.T.astype(float),V.T.astype(float),rcond=None)[0].T
                if np.abs(X-np.round(X)).max()<1e-9: B=np.round(X).astype(int);break
        s.C=B;s.rk=rk
        # signed group: permutations p, signs e: root i -> e[i]*root p[i]
        def signed(f):
            p=[];e=[]
            for v in V:
                w=tuple(f(v));i=r.ix[w];p.append(i);e.append(1 if tuple(V[i])==w else -1)
            return tuple(p),tuple(e)
        G=V@V.T;gen=[signed(lambda v,i=i:v-(2*int(v@V[i])//int(G[i,i]))*V[i]) for i in range(m)]
        if name[0]=='D': gen.append(signed(lambda v:np.r_[-v[0],v[1:]]))
        if name=='D4': H=np.array([[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]);gen.append(signed(lambda v:(H@v)//2))
        idt=(tuple(range(m)),(1,)*m);S={idt};fr=[idt]
        while fr:
            nf=[]
            for p,e in fr:
                for q,f in gen:
                    k=(tuple(q[x] for x in p),tuple(a*f[x] for a,x in zip(e,p)))
                    if k not in S: S.add(k);nf.append(k)
            fr=nf
        s.G=sorted(S);s.P=r.patterns();s.orb,s.osz=r.orbits(s.P);s.no=len(s.osz);s.wt=1/s.osz[s.orb]
        s.dens=np.array([np.mean([bin(p).count('1')/m for p in s.P[s.orb==o]]) for o in range(s.no)])
        # flats
        s.flats={0:{frozenset()}}
        for k in range(1,rk+1):
            s.flats[k]=set()
            for F in s.flats[k-1]:
                for i in range(m):
                    if i in F: continue
                    s.flats[k].add(s.span(set(F)|{i}))
    def span(s,I):
        I=sorted(I)
        if not I: return frozenset()
        M=s.V[I];rk=np.linalg.matrix_rank(M);return frozenset(i for i in range(s.m) if i in I or np.linalg.matrix_rank(np.vstack([M,s.V[i]]))==rk)
    def rank(s,I): return int(np.linalg.matrix_rank(s.V[sorted(I)])) if I else 0
    def restrict(s,F): # patterns restricted to ordered list F
        x=np.zeros(len(s.P),dtype=np.int64)
        for j,i in enumerate(F): x|=((s.P>>i)&1)<<j
        return x
    def amalgams(s,k):
        "for each orbit of flats L1 of rank k: signed g with L1,gL1 independent over the flat L0 they share (fixed pointwise up to one common sign), K a summand"
        done=set();out=[]
        for F in sorted(s.flats[k],key=sorted):
            if F in done: continue
            for p,e in s.G: done.add(frozenset(p[i] for i in F))
            Fl=sorted(F);seen={}
            for p,e in s.G:
                F2=frozenset(p[i] for i in F);L0=F&F2
                key=(F2,);
                if any(p[i]!=i for i in L0): continue
                if len({e[i] for i in L0})>1: continue
                if key not in seen:
                    U=F|F2;r0=s.rank(L0);seen[key]=(s.rank(U)==2*k-r0) and summand(s.C[sorted(U)],2*k-r0)
                if seen[key]: out.append((Fl,p,e,sorted(L0)))
        # deduplicate: (L1, p|L1) up to conjugation by the stabiliser of L1 and inversion
        res={}
        perms={}
        for Fl,p,e,L0 in out:
            FF=frozenset(Fl)
            if FF not in perms: perms[FF]=[(h,) for h in {q for q,_ in s.G} if frozenset(h[i] for i in Fl)==FF]
            def key(p):
                best=None
                for (h,) in perms[FF]:
                    inv=[0]*s.m
                    for a_,b_ in enumerate(h): inv[b_]=a_
                    k=tuple(h[p[inv[i]]] for i in Fl)
                    if best is None or k<best: best=k
                return best
            key0=(FF,tuple(p[i] for i in Fl))
            if key0 in res: continue
            kk=key(p);res[key0]=(kk,Fl,p,e,L0)
        fin={}
        for kk,Fl,p,e,L0 in res.values(): fin.setdefault((frozenset(Fl),kk,e[L0[0]] if L0 else 0),(Fl,p,e,L0))
        return list(fin.values())
    def tensor(s,Fl,p,L0,ind=None):
        "coefficients: dict tau -> (list of patterns, array [orbit, i, j])"
        a=s.restrict(Fl);b=s.restrict([p[i] for i in Fl]);t=s.restrict(L0);w=s.wt.copy()
        if ind is not None: w=w*((s.P>>ind)&1)
        return a,b,t,w
def blocks(S,ks,maxper=6):
    "PSD blocks M0 and localizer pairs"
    psd=[];loc=[];seen=set()
    def build(Fl,p,L0,ind,rows):
        a,b,t,w=S.tensor(Fl,p,L0,ind);R={}
        for tau,pats in rows.items():
            q=(t==tau);n=len(pats);ia=np.searchsorted(pats,a[q]);ib=np.searchsorted(pats,b[q]);T=np.zeros((S.no,n,n));np.add.at(T,(S.orb[q],ia,ib),w[q]);R[tau]=(T+T.transpose(0,2,1))/2
        return R
    def rowsof(Fl,L0):
        a=S.restrict(Fl);t=S.restrict(L0);return {tau:np.unique(a[t==tau]) for tau in np.unique(t)}
    # canonical reps of tau under nothing (kept simple)
    AM={k:S.amalgams(k) for k in ks}
    for k in ks:
        for Fl,p,e,L0 in AM[k]:
            rows=rowsof(Fl,L0);R=build(Fl,p,L0,None,rows)
            for tau,T in R.items():
                h=(T.shape,tuple(np.round(np.sort(T.reshape(S.no,-1),axis=1).sum(1)*1e6).astype(int)),tuple(np.round((T**2).sum((1,2))*1e9).astype(np.int64)),tuple(np.round((np.einsum('oii->o',T))*1e9).astype(np.int64)))
                if h in seen or T.shape[1]==0: continue
                seen.add(h);psd.append((k,len(L0),T))
    lseen=set()
    for k in ks:
        for Fl,p,e,L0 in AM[k]:
            for i in Fl:
                if i in S.span(L0): continue
                for sg in (1,-1): # x=phi(v), y=phi(g v) up to the common sign that fixes L0
                    if L0 and sg!=e[L0[0]]: continue
                    w=S.V[i]-sg*e[i]*S.V[p[i]];j=S.r.ix.get(tuple(int(x) for x in w))
                    if j is None: continue
                    fl=S.span(set(L0)|{i})
                    # M0: amalgam over span(L0,i)
                    hs=[a for a in AM[k] if a[0]==Fl and set(a[3])==set(fl) and (len(fl)==0 or True)]
                    if set(fl)==set(Fl): h0=(tuple(range(S.m)),None)
                    elif hs: h0=(hs[0][1],None)
                    else: continue
                    rows=rowsof(Fl,L0);R1=build(Fl,p,L0,j,rows);R0=build(Fl,h0[0],L0,None,rows)
                    for tau in R1:
                        T1,T0=R1[tau],R0[tau];h=(T1.shape,tuple(np.round(T1.sum((1,2))*1e6).astype(int)),tuple(np.round((T1**2).sum((1,2))*1e9).astype(np.int64)),tuple(np.round(np.einsum('oii->o',T1)*1e9).astype(np.int64)),tuple(np.round((T0**2).sum((1,2))*1e9).astype(np.int64)))
                        if h in lseen: continue
                        lseen.add(h);loc.append((k,len(L0),T1,T0))
    return psd,loc
def law(S,md,D):
    "exact z for a set D in prod Z_m (all homs)"
    n=int(np.prod(md));el=list(itertools.product(*map(range,md)));idx={e:i for i,e in enumerate(el)};E=np.array(el);inD=np.zeros(n,bool);inD[[idx[tuple(d)] for d in D]]=True
    mul=np.array([1]);w=np.ones(len(md),int)
    for i in range(len(md)-2,-1,-1): w[i]=w[i+1]*md[i+1]
    z=np.zeros(S.no);tot=n**S.rk;N=min(tot,3000000);rng=np.random.default_rng(1)
    X=np.array(np.unravel_index(np.arange(tot),(n,)*S.rk)).T if tot<=3200000 else rng.integers(n,size=(N,S.rk))
    for ch in range(0,len(X),200000):
        x=E[X[ch:ch+200000]];pat=np.zeros(len(x),np.int64)
        for i in range(S.m): v=np.tensordot(x,S.C[i],axes=(1,0))%np.array(md);pat|=inD[v@w].astype(np.int64)<<i
        q=np.searchsorted(S.P,pat);assert (S.P[q]==pat).all();z+=np.bincount(S.orb[q],minlength=S.no)
    return z/len(X),tot<=3200000
