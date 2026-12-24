# For fixed beta0: is there a pseudo-distribution y (flag PSD) whose root-type moments are mixtures of
# feasible points (m,e) all of whose pattern halves cost >= beta0 ?   infeasible  ==> beta < beta0.
import sys,time,math,numpy as np,scipy.sparse as sp,clarabel
from math import factorial,comb
from itertools import permutations,combinations
from collections import Counter
from numba import njit,prange
@njit(cache=True)
def bval(m,E0,E,n,h):
    # min of sum_{p<q}E[p,q]f_p f_q + E0/2 f_0^2 , 0<=f<=1, sum m f = h ; pattern 0 has inner edges
    best=1e9; k=n-1
    for T in range(1<<k):
        mT=0.0;cT=0.0;b0=0.0
        for i in range(k):
            if T>>i&1:
                mT+=m[i+1]; b0+=E[0,i+1]
                for j in range(i):
                    if T>>j&1: cT+=E[i+1,j+1]
        if mT>h+1e-15: continue
        if mT+m[0]>=h-1e-15 and m[0]>0:
            s=(h-mT)/m[0]; s=min(max(s,0.0),1.0); c=cT+b0*s+E0/2*s*s
            if c<best: best=c
        for p in range(k):
            if T>>p&1 or m[p+1]<=1e-14: continue
            bp=0.0
            for i in range(k):
                if T>>i&1: bp+=E[p+1,i+1]
            # f_0=s, f_p=(h-mT-m0 s)/mp in [0,1]
            r=h-mT; lo=0.0; hi=1.0
            if m[0]>1e-14: lo=max(0.0,(r-m[p+1])/m[0]); hi=min(1.0,r/m[0])
            else:
                if r>m[p+1]: continue
            if lo>hi: continue
            # cost(s)=cT+b0 s+E0/2 s^2+bp u+E0p s u , u=(r-m0 s)/mp
            a2=E0/2-E[0,p+1]*m[0]/m[p+1]; a1=b0-bp*m[0]/m[p+1]+E[0,p+1]*r/m[p+1]; a0=cT+bp*r/m[p+1]
            for c in range(3):
                if c==0:s=lo
                elif c==1:s=hi
                else:
                    if a2<=0: continue
                    s=min(max(-a1/(2*a2),lo),hi)
                v=a0+a1*s+a2*s*s
                if v<best: best=v
    return best
class Type:
    def __init__(s,k,adj,names,D,N):
        s.k,s.adj,s.N=k,adj,N; ind=lambda q:all(not(q>>i&1 and adj[i]&q) for i in range(k))
        s.pats=sorted([q for q in range(1<<k) if ind(q)]); s.n=len(s.pats); pos={q:i for i,q in enumerate(s.pats)}
        s.pairs=[(0,0)]+[(pos[p],pos[q]) for p in s.pats for q in s.pats if p<q and p&q==0]
        s.pp=np.array(s.pairs); pidx={pq:i for i,pq in enumerate(s.pairs)}
        auts=[a for a in permutations(range(k)) if all(((adj[i]>>j)&1)==((adj[a[i]]>>a[j])&1) for i in range(k) for j in range(k))]
        im=lambda q,a:sum(1<<a[i] for i in range(k) if q>>i&1)
        # raw monomials: exponent rows over (m_0..,e_0..)
        rows=[];ids=[];cf=[]; dim=s.n+len(s.pairs); s.dim=dim
        for t,nm in enumerate(names):
            ed=[((x-1000)//32,(x-1000)%32) for x in nm if x>=1000]; sg=[x for x in nm if x<1000]; seen=set()
            for a in auts:
                e2=tuple(sorted(tuple(sorted((im(x,a),im(y,a)))) for x,y in ed)); s2=tuple(sorted(im(x,a) for x in sg)); seen.add((e2,s2))
            for e2,s2 in seen:
                r=[0]*dim; c=1.0; ce=Counter(e2); cs=Counter(s2); c*=factorial(len(e2)); 
                for (x,y),q in ce.items(): c/=factorial(q); r[s.n+pidx[(pos[x],pos[y])]]+=q; c*=2.0**q if x!=y else 1.0
                c*=factorial(len(s2))
                for x,q in cs.items(): c/=factorial(q); r[pos[x]]+=q
                rows.append(r);ids.append(t);cf.append(c)
        s.exp=np.array(rows,dtype=np.int64);s.ids=np.array(ids);s.cf=np.array(cf);s.D=D;s.nm=len(names)
        L=max(sum(r) for r in rows); s.fac=np.array([[d for d in range(dim) for _ in range(r[d])]+[-1]*(L-sum(r)) for r in rows],dtype=np.int64)
        # intersecting families (maximal) of nonempty patterns -> mass <= 2/5
        P=[i for i in range(1,s.n)]; fam=set()
        def ext(cur,c):
            if not c:
                fam.add(tuple(cur)) ; return
            for j,x in enumerate(c): ext(cur+[x],[y for y in c[j+1:] if s.pats[x]&s.pats[y]])
        fam={tuple(x for x in P if s.pats[x]>>i&1) for i in range(k)} if len(P)>9 else (ext([],P),fam)[1]      # many patterns: only root neighbourhoods (weaker, still valid)
        fam=[set(f) for f in fam]; fam=[f for f in fam if not any(f<g for g in fam)]
        s.F=np.zeros((len(fam),s.n)); 
        for i,f in enumerate(fam): s.F[i,list(f)]=1
        s.pts=np.zeros((0,dim)); s.b=np.zeros(0)
    def phi(s,X):
        V=np.ones((len(X),len(s.exp)))
        for d in range(s.dim):
            q=s.exp[:,d]; 
            for e in range(1,q.max()+1): V[:,q>=e]*=X[:,[d]]
        V*=s.cf; return V@sp.csr_matrix((np.ones(len(s.ids)),(np.arange(len(s.ids)),s.ids)),shape=(len(s.ids),s.nm)).toarray() if False else np.asarray(sp.csr_matrix((np.ones(len(s.ids)),(s.ids,np.arange(len(s.ids)))),shape=(s.nm,len(s.ids)))@V.T).T
@njit(cache=True)
def feas(x,n,pp,F,al,rlo,rhi):
    for i in range(n):
        if x[i]<0: return False
    for f in range(F.shape[0]):
        t=0.0
        for i in range(n): t+=F[f,i]*x[i]
        if t>al+1e-12: return False
    deg=np.zeros(n); tot=0.0
    for j in range(pp.shape[0]):
        p,q=pp[j]; e=x[n+j]
        if e<0: return False
        if p==q:
            if e>x[p]*x[p]/2+1e-15: return False
            deg[p]+=e; tot+=e
        else:
            if e>x[p]*x[q]+1e-15: return False
            deg[p]+=e;deg[q]+=e;tot+=2*e
    for i in range(n):
        if deg[i]>al*x[i]+1e-12: return False
    return rlo-1e-12<=tot<=rhi+1e-12
@njit(cache=True,fastmath=True)
def pval(x,fac,w):
    s=0.0
    for r in range(fac.shape[0]):
        v=w[r]
        for d in range(fac.shape[1]):
            q=fac[r,d]
            if q<0: break
            v*=x[q]
        s+=v
    return s
@njit(cache=True,parallel=True)
def pricemany(X,n,pp,F,al,rlo,rhi,fac,w,b0,iters,seed):
    Y=X.copy(); B=np.zeros(len(X)); V=np.zeros(len(X))
    for i in prange(len(X)):
        y,b,v=climb(X[i].copy(),n,pp,F,al,rlo,rhi,fac,w,b0,iters,seed+i,1); Y[i]=y;B[i]=b;V[i]=v
    return Y,B,V
@njit(cache=True,parallel=True)
def seedmany(X,n,pp,F,al,rlo,rhi,fac,b0,iters,seed):
    Y=X.copy(); B=np.zeros(len(X)); w=np.zeros(len(fac))
    for i in prange(len(X)):
        y,b,v=climb(X[i].copy(),n,pp,F,al,rlo,rhi,fac,w,b0,iters,seed+i,0); Y[i]=y;B[i]=b
    return Y,B
@njit(cache=True,fastmath=True)
def onecost(m,E,n,T,p,h):
    # best half: patterns of T full (bits for patterns 1..n-1), p fractional (p=0: only pattern 0 fractional), pattern 0 free
    mT=0.0;cT=0.0;b0=0.0;bp=0.0
    for i in range(1,n):
        if T>>(i-1)&1:
            mT+=m[i]; b0+=E[0,i]; bp+=E[p,i]
            for j in range(1,i):
                if T>>(j-1)&1: cT+=E[i,j]
    return line(m,E,p,h,mT,cT,b0,bp)
@njit(cache=True,fastmath=True,inline='always')
def line(m,E,p,h,mT,cT,b0,bp):
    r=h-mT
    if r<-1e-15: return 1e9
    e2=E[0,0]/2
    if p==0:
        if m[0]<=1e-14:
            return cT if r<=1e-14 else 1e9
        s=r/m[0]
        if s>1+1e-13: return 1e9
        return cT+b0*s+e2*s*s
    mp=m[p]
    if mp<=1e-14: return 1e9
    lo=0.0;hi=1.0
    if m[0]>1e-14: lo=max(0.0,(r-mp)/m[0]);hi=min(1.0,r/m[0])
    elif r>mp: return 1e9
    if lo>hi: return 1e9
    a2=e2-E[0,p]*m[0]/mp;a1=b0-bp*m[0]/mp+E[0,p]*r/mp;a0=cT+bp*r/mp
    v=min(a0+lo*(a1+a2*lo),a0+hi*(a1+a2*hi))
    if a2>0:
        s=min(max(-a1/(2*a2),lo),hi); v=min(v,a0+s*(a1+a2*s))
    return v
@njit(cache=True,fastmath=True)
def fullmin(m,E,n,h,stop):
    # enumerate all (T,p); returns min, argmin ; leaves early once below stop
    k=n-1; S=1<<k; mt=np.zeros(S);ct=np.zeros(S);B=np.zeros((S,n)); best=1e9;bT=0;bpi=0
    for T in range(S):
        if T:
            l=0
            while not (T>>l&1): l+=1
            R=T&(T-1); mt[T]=mt[R]+m[l+1]; ct[T]=ct[R]+B[R,l+1]
            for q in range(n): B[T,q]=B[R,q]+E[l+1,q]
        if mt[T]>h+1e-15: continue
        for p in range(n):
            if p and (T>>(p-1)&1): continue
            v=line(m,E,p,h,mt[T],ct[T],B[T,0],B[T,p])
            if v<best:
                best=v;bT=T;bpi=p
        if best<stop: return best,bT,bpi
    return best,bT,bpi
@njit(cache=True)
def b_of(x,n,pp):
    E=np.zeros((n,n))
    for j in range(1,pp.shape[0]):
        p,q=pp[j];E[p,q]=x[n+j];E[q,p]=x[n+j]
    E[0,0]=x[n]
    return fullmin(x[:n],E,n,0.5,-1.0)[0]
@njit(cache=True)
def climb(x,n,pp,F,al,rlo,rhi,exp,w,b0,iters,seed,mode):
    np.random.seed(seed); dim=len(x); step=0.1; E=np.zeros((n,n)); C=np.zeros((24,2),np.int64); nc=0; pos=0
    def_h=0.5
    def_px=pval(x,exp,w) if mode else 0.0
    px=def_px
    for q in range(pp.shape[0]): E[pp[q,0],pp[q,1]]=x[n+q];E[pp[q,1],pp[q,0]]=x[n+q]
    bx,tb,pb=fullmin(x[:n],E,n,def_h,-1.0); C[0,0]=tb;C[0,1]=pb;nc=1
    for it in range(iters):
        y=x.copy(); st=step*10**(-3*np.random.random()); u=np.random.random()
        if u<0.45:
            i=np.random.randint(n);j=np.random.randint(n)
            if i==j: continue
            t=min(st,y[i]); y[i]-=t;y[j]+=t
            for q in range(pp.shape[0]):
                a,b=pp[q]; o=x[a]*x[b]
                if o>1e-14: y[n+q]=x[n+q]/o*y[a]*y[b]
        elif u<0.9:
            q=np.random.randint(dim-n); a,b=pp[q]; cap=y[a]*y[b]*(0.5 if a==b else 1.0); y[n+q]+=st*(2*np.random.random()-1)*cap*6; y[n+q]=min(max(y[n+q],0.0),cap)
        else:
            q=np.random.randint(dim-n); r=np.random.randint(dim-n); t=st*0.05*np.random.random(); t=min(t,y[n+q]); y[n+q]-=t; y[n+r]+=t
        if mode:
            py=pval(y,exp,w)
            if py>px: continue
        if not feas(y,n,pp,F,al,rlo,rhi): continue
        for q in range(pp.shape[0]): E[pp[q,0],pp[q,1]]=y[n+q];E[pp[q,1],pp[q,0]]=y[n+q]
        thr=b0 if mode else bx; bad=False
        for c in range(nc):
            if onecost(y[:n],E,n,C[c,0],C[c,1],def_h)<thr: bad=True;break
        if bad: continue
        by,tb,pb=fullmin(y[:n],E,n,def_h,thr)
        if by<thr:
            if nc<24: C[nc,0]=tb;C[nc,1]=pb;nc+=1
            else: C[pos,0]=tb;C[pos,1]=pb;pos=(pos+1)%24
            continue
        x=y;bx=by
        if mode: px=py
        elif bx>=b0: break
    return x,bx,px
def lift(types,d,N,m):
    """express moments computed at size N-1 through densities of size N"""
    r=np.loadtxt(f'{d}/down.txt',dtype=int); Dn=sp.csr_matrix((np.ones(len(r))/N,(r[:,0],r[:,1])))
    for t in types: t.D=(t.D@Dn).tocsr()
    return types
def linear_only(types):
    """keep only monomials with at most one edge factor, so that every separating polynomial is linear in the densities e"""
    for t in types:
        g=np.zeros(t.nm); np.maximum.at(g,t.ids,t.exp[:,t.n:].sum(axis=1)); keep=np.where(g<=1)[0]; new=-np.ones(t.nm,int); new[keep]=np.arange(len(keep)); q=new[t.ids]>=0
        t.exp,t.fac,t.cf,t.ids=t.exp[q],t.fac[q],t.cf[q],new[t.ids[q]]; t.D=t.D.tocsr()[keep]; t.nm=len(keep)
    return types
def reduce_psd(psd,d,m):
    """block-diagonalise with an elementary abelian 2-group of automorphisms; entries become (B^T M_H B) in triangle form"""
    L=open(f'{d}/sym.txt').read().split('\n'); i=0; out=[]
    for k,n,t in psd:
        kk,nn,na=map(int,L[i].split()); assert kk==k and nn==n; gens=[np.array(list(map(int,l.split()[1:]))) for l in L[i+1:i+1+na]]; i+=1+na
        # greedy maximal commuting set of involutions
        G=[]
        els=[np.arange(n)]
        for g in gens:
            if any((g==e).all() for e in els): continue
            if all((g[h]==h[g]).all() for h in G): G.append(g); els+= [e[g] for e in els]
        rows,cols,h,v=t[:,0],t[:,1],t[:,2],t[:,3].astype(float)
        off=rows!=cols; R=np.r_[rows,cols[off]];C=np.r_[cols,rows[off]];H=np.r_[h,h[off]];V=np.r_[v,v[off]]
        orb={}; basis={}
        for x in range(n):
            o=frozenset(int(e[x]) for e in els)
            if o in orb: continue
            orb[o]=1
            for chi in range(1<<len(G)):
                vec={}
                for ei in range(len(els)):
                    # element index -> subset of generators (els built by doubling)
                    s=(-1)**bin(ei&chi).count('1'); y=int(els[ei][x]); vec[y]=vec.get(y,0)+s
                vec={a:b for a,b in vec.items() if b}
                if vec:
                    g=min(abs(b) for b in vec.values()); basis.setdefault(chi,[]).append({a:b//g for a,b in vec.items()})
        for chi,B in sorted(basis.items()):
            r=len(B); I=[a for q in range(r) for a in B[q]];J=[q for q in range(r) for a in B[q]];W=[B[q][a] for q in range(r) for a in B[q]]
            BM=sp.csr_matrix((np.array(W,float),(I,J)),shape=(n,r))
            # expand: entry (R,C,H,V) -> all (q1,q2)
            Rr=BM[R];Cc=BM[C]; nr=np.diff(Rr.indptr);nc=np.diff(Cc.indptr); 
            # each flag lies in at most one basis vector per character
            ok=(nr>0)&(nc>0); q1=np.zeros(len(R),int);w1=np.zeros(len(R));q1[nr>0]=Rr.indices;w1[nr>0]=Rr.data;q2=np.zeros(len(R),int);w2=np.zeros(len(R));q2[nc>0]=Cc.indices;w2[nc>0]=Cc.data
            a,b,hh,vv=q1[ok],q2[ok],H[ok],(V*w1*w2)[ok]; up=a<=b; M=sp.coo_matrix((vv[up],(a[up]*r+b[up],hh[up])),shape=(r*r,m)).tocsr().tocoo(); nz=np.abs(M.data)>1e-9
            if nz.sum()==0: continue
            out.append((k,r,np.c_[M.row[nz]//r,M.row[nz]%r,M.col[nz],np.round(M.data[nz]).astype(int)]))
    return out
def load(N,d,ks):
    mods=[l.split() for l in open(f'{d}/models.txt')]; m=len(mods); e=np.array([int(x[0]) for x in mods])
    psd=[];raw=np.fromfile(f'{d}/psd.bin',dtype=np.int32).reshape(-1,4);o=0
    for l in open(f'{d}/psd.txt'):
        k,n,c=map(int,l.split());psd.append((k,n,raw[o:o+c]));o+=c
    psd=reduce_psd(psd,d,m)
    types=[];raw=np.fromfile(f'{d}/mom.bin',dtype=np.int32).reshape(-1,3);o=0;L=open(f'{d}/mom.txt').read().split('\n');i=0
    while i<len(L) and L[i]:
        a,b=L[i].split('|');a=list(map(int,a.split()));nm,c=map(int,b.split());names=[tuple(map(int,x.split())) for x in L[i+1:i+1+nm]];i+=1+nm
        t=raw[o:o+c];o+=c
        if a[0] in ks: types.append(Type(a[0],a[2:],names,sp.csr_matrix((t[:,2]/factorial(N),(t[:,0],t[:,1])),shape=(nm,m)),N))
    return dict(N=N,m=m,edges=e,psd=psd),types
def master(D,types,b0,extra=None):
    """min |violation| ; returns objective, x=(y,mu..., ) and the separating polynomials P (reduced cost of a point = P.phi)"""
    import ipm
    m=D['m']
    if 'BL' not in D: D['BL']=ipm.Blocks(D['psd'],m)
    sel=[np.where(t.b>=b0-1e-9)[0] for t in types]; neq=sum(t.nm for t in types); nmu=sum(len(s) for s in sel)
    A=np.zeros((neq+1,m)); A[-1]=1; B=np.zeros((neq+1,nmu+2*neq)); r=c=0; scl=[]
    for t,s in zip(types,sel):
        sc=np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9); A[r:r+t.nm]=(sp.diags(1/sc)@t.D).toarray(); B[r:r+t.nm,c:c+len(s)]=-t.phi(t.pts[s]).T/sc[:,None]; r+=t.nm;c+=len(s); scl.append(sc)
    k=np.arange(neq); B[k,nmu+k]=1; B[k,nmu+neq+k]=-1; b=np.zeros(neq+1); b[-1]=1; cc=np.zeros(B.shape[1]); cc[nmu:]=1
    R=ipm.solve(D['BL'],A,B,b,cc,tol=1e-7); P=[];o=0; D['last']=R
    for t,sc in zip(types,scl): P.append(R['lam'][o:o+t.nm]/sc); o+=t.nm
    return R['obj'],np.r_[R['y'],R['u']],P,R['status']
def seedpts(t,b0,rng,cnt,al,rlo,rhi,iters=8000):
    X=[]
    while len(X)<2*cnt:
        x=np.zeros(t.dim); x[:t.n]=rng.dirichlet(np.ones(t.n)*rng.choice([.3,1,3])); c=rng.choice([1,.6,.3])
        for j,(p,q) in enumerate(t.pairs): x[t.n+j]=x[p]*x[q]*(.5 if p==q else 1)*(1-c*rng.random())
        for _ in range(12):
            if feas(x,t.n,t.pp,t.F,al,rlo,rhi): X.append(x); break
            x[t.n:]*=.85
    Y,B=seedmany(np.array(X),t.n,t.pp,t.F,al,rlo,rhi,t.fac,b0,iters,int(rng.integers(1<<30))); ok=B>=b0
    return Y[ok][:cnt],B[ok][:cnt]
def addpts(t,Y,B):
    t.pts=np.vstack([t.pts,Y]); t.b=np.r_[t.b,B]
def mass(types,W):
    # total mass of a type: k=1: 1 ; k=2: the two types share 1 ; 2K2: at most 1/3
    r=0.0; two=[0.0]
    for t,w in zip(types,W):
        if t.k==1: r+=w
        elif t.k==2: two.append(w)
        elif t.k==4: r+=w/3
        else: r+=w
    return r+min(two)
def decide(D,types,b0,rng,rounds=100,al=0.4,rlo=None,rhi=0.4,budget=60,seeds=200,log=None,per=120,iters=5000,cap=700,alpha=0.6):
    """returns (False,(P,v,L)) when the certificate value L>0 (numerically infeasible), (True,y) when feasible"""
    T0=time.time()
    if rlo is None: rlo=8*b0   # the constant half costs rho/8
    for t in types:
        need=seeds-int((t.b>=b0).sum())
        if need>0: addpts(t,*seedpts(t,b0,rng,need,al,rlo,rhi))
    C=None; best=(None,-1e9)
    def price(P,X=None,iters=iters):
        W=[];new=0;o=D['m']
        for t,p in zip(types,P):
            ok=np.where(t.b>=b0-1e-9)[0]; mu=X[o:o+len(ok)]; o+=len(ok); w=p[t.ids]*t.cf; pv=t.phi(t.pts[ok])@p; act=ok[np.argsort(-mu)[:per//3]]; low=ok[np.argsort(pv)[:per//3]]; S=np.r_[act,low,rng.choice(ok,per//3)]
            Y,B,V=pricemany(t.pts[S],t.n,t.pp,t.F,al,rlo,rhi,t.fac,w,b0,1500 if t.k<3 else 4000 if t.k==3 else 15000,int(rng.integers(1<<30))); W.append(min(0.0,V.min())); g=V<-1e-9
            t.new=(Y[g],B[g]); new+=int(g.sum())
            if len(ok)>cap:
                keep=np.ones(len(t.b),bool); keep[ok[np.argsort(pv)[cap*3//4:]]]=False; keep[ok[np.argsort(-mu)[:t.nm]]]=True; t.pts=t.pts[keep]; t.b=t.b[keep]
        for t in types:
            if len(t.new[0]): addpts(t,*t.new)
        return W,new
    for it in range(rounds):
        t0=time.time(); v,x,P,st=master(D,types,b0); t1=time.time()
        if v<2e-6: return True,x
        if C is None: Ps,vs=P,v
        else: Ps=[alpha*c+(1-alpha)*p for c,p in zip(C[0],P)]; vs=alpha*C[1]+(1-alpha)*v
        nnew=len(types); W,new=price(Ps,x); L=vs+mass(types,W)
        if L>best[1]: best=(Ps,L); C=(Ps,vs)
        else: C=(C[0],C[1]) 
        if log: print(f'   b0 {b0:.5f} it {it} obj {v:.3e} cert {best[1]:.2e} (now {L:.2e}) {st} atoms {[int((t.b>=b0-1e-9).sum()) for t in types]} new {new} master {t1-t0:.1f}s price {time.time()-t1:.1f}s',file=log,flush=True)
        if best[1]>0: return False,(best[0],v,best[1])
        if new<5: W,new=price(P,x)
        if time.time()-T0>budget: break
    return None,(best[0],v,best[1])
if __name__=='__main__':
    N=int(sys.argv[1]);d=sys.argv[2];ks=list(map(int,sys.argv[3].split(',')));B0=list(map(float,sys.argv[4].split(',')));bud=float(sys.argv[5]); D,types=load(N,d,ks); rng=np.random.default_rng(int(sys.argv[6]) if len(sys.argv)>6 else 0)
    for b0 in B0:
        T0=time.time(); r,inf=decide(D,types,b0,rng,budget=bud,log=sys.stdout)
        if r: np.save(f'y_N{N}_{"".join(map(str,ks))}_{b0:.4f}.npy',inf[:D['m']])
        print(f'N={N} k={ks} b0={b0:.5f} feasible={r} info={inf[1:] if isinstance(inf,tuple) else ""} t={time.time()-T0:.0f}',flush=True)
