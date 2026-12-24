# Coloured version: 1/red = vertices of an optimal half S, cost(S)=b0 exactly, every half costs >= b0.
import sys,time,math,pickle,numpy as np,scipy.sparse as sp
from math import factorial,comb
from itertools import permutations
from collections import Counter
from numba import njit,prange
import ipm
from atoms import reduce_psd,pval
@njit(cache=True,fastmath=True)
def halfmin(m,E,n,z0,z1,h,stop):
    """min cost of a half constant on patterns.  z0,z1: the two patterns with inner edges (E[z,z]/2 f^2)"""
    oth=np.zeros(n,np.int64);k=0
    for i in range(n):
        if i!=z0 and i!=z1: oth[k]=i;k+=1
    S=1<<k; mt=np.zeros(S);ct=np.zeros(S);B=np.zeros((S,n));best=1e9; m0=m[z0];m1=m[z1];e00=E[z0,z0]/2;e11=E[z1,z1]/2;e01=E[z0,z1]
    for T in range(S):
        if T:
            l=0
            while not (T>>l&1): l+=1
            R=T&(T-1); q=oth[l]; mt[T]=mt[R]+m[q]; ct[T]=ct[R]+B[R,q]
            for j in range(n): B[T,j]=B[R,j]+E[q,j]
        r=h-mt[T]; c0=ct[T]
        if r<-1e-13: continue
        b0=B[T,z0];b1=B[T,z1]
        # no fractional independent pattern: m0 s0+m1 s1=r
        if m0+m1>=r-1e-13:
            if m0>1e-13 and m1>1e-13:
                lo=max(0.0,(r-m1)/m0);hi=min(1.0,r/m0)
                # s1=(r-m0 s)/m1
                g=m0/m1;q0=r/m1; a2=e00+e11*g*g-e01*g; a1=b0-b1*g-2*e11*q0*g+e01*q0; a0=c0+b1*q0+e11*q0*q0
                v=min(a0+lo*(a1+a2*lo),a0+hi*(a1+a2*hi))
                if a2>0:
                    s=min(max(-a1/(2*a2),lo),hi); v=min(v,a0+s*(a1+a2*s))
                if v<best: best=v
            elif m0>1e-13:
                s=min(r/m0,1.0); v=c0+b0*s+e00*s*s
                if v<best: best=v
            elif m1>1e-13:
                s=min(r/m1,1.0); v=c0+b1*s+e11*s*s
                if v<best: best=v
            elif r<1e-13:
                if c0<best: best=c0
        for ii in range(k):
            if T>>ii&1: continue
            p=oth[ii]; mp=m[p]
            if mp<=1e-13 or m0+m1+mp<r: continue
            bp=B[T,p]; g0=m0/mp;g1=m1/mp;q0=r/mp; x0=E[z0,p];x1=E[z1,p]
            # u=q0-g0 s0-g1 s1
            A00=e00-x0*g0;A11=e11-x1*g1;A01=e01-x0*g1-x1*g0;L0=b0-bp*g0+x0*q0;L1=b1-bp*g1+x1*q0;K=c0+bp*q0
            for a in range(2):
                for b in range(2):
                    u=q0-g0*a-g1*b
                    if 0<=u<=1:
                        v=K+L0*a+L1*b+A00*a+A11*b+A01*a*b
                        if v<best: best=v
                if A11>1e-15:
                    s=-(L1+A01*a)/(2*A11); u=q0-g0*a-g1*s
                    if 0<=s<=1 and 0<=u<=1:
                        v=K+L0*a+A00*a+s*(L1+A01*a)+A11*s*s
                        if v<best: best=v
                if A00>1e-15:
                    s=-(L0+A01*a)/(2*A00); u=q0-g1*a-g0*s
                    if 0<=s<=1 and 0<=u<=1:
                        v=K+L1*a+A11*a+s*(L0+A01*a)+A00*s*s
                        if v<best: best=v
            det=4*A00*A11-A01*A01
            if A00>0 and det>1e-18:
                s0=(-2*A11*L0+A01*L1)/det;s1=(-2*A00*L1+A01*L0)/det;u=q0-g0*s0-g1*s1
                if 0<=s0<=1 and 0<=s1<=1 and 0<=u<=1:
                    v=K+L0*s0+L1*s1+A00*s0*s0+A11*s1*s1+A01*s0*s1
                    if v<best: best=v
        if best<stop: return best
    return best
class TypeC:
    def __init__(s,k,col,adj,names,D,N):
        s.k,s.col,s.adj,s.N=k,col,adj,N; ind=lambda q:all(not(q>>i&1 and adj[i]&q) for i in range(k)); mask=(1<<k)-1
        s.pats=[q for q in range(2<<k) if ind(q&mask)]; s.n=len(s.pats); pos={q:i for i,q in enumerate(s.pats)}; s.z0=pos[0]; s.z1=pos[1<<k]
        s.pairs=[(pos[p],pos[q]) for p in s.pats for q in s.pats if p<=q and (p&q&mask)==0 and (p!=q or p&mask==0)]
        s.pp=np.array(s.pairs);pidx={x:i for i,x in enumerate(s.pairs)}; s.red=np.array([p>>k&1 for p in s.pats]); s.rr=np.array([s.red[a] and s.red[b] for a,b in s.pairs]).astype(np.int64)
        auts=[a for a in permutations(range(k)) if all(col[i]==col[a[i]] for i in range(k)) and all(((adj[i]>>j)&1)==((adj[a[i]]>>a[j])&1) for i in range(k) for j in range(k))]
        im=lambda q,a:(q&(1<<k))|sum(1<<a[i] for i in range(k) if q>>i&1)
        rows=[];ids=[];cf=[];dim=s.n+len(s.pairs);s.dim=dim
        for t,nm in enumerate(names):
            ed=[((x-1000)//32,(x-1000)%32) for x in nm if x>=1000];sg=[x for x in nm if x<1000];seen=set()
            for a in auts: seen.add((tuple(sorted(tuple(sorted((im(x,a),im(y,a)))) for x,y in ed)),tuple(sorted(im(x,a) for x in sg))))
            for e2,s2 in seen:
                r=[0]*dim;ce=Counter(e2);cs=Counter(s2);c=float(factorial(len(e2)))
                for (x,y),q in ce.items(): c/=factorial(q); r[s.n+pidx[(pos[x],pos[y])]]+=q; c*=2.0**q if x!=y else 1.0
                c*=factorial(len(s2))
                for x,q in cs.items(): c/=factorial(q); r[pos[x]]+=q
                rows.append(r);ids.append(t);cf.append(c)
        s.exp=np.array(rows);s.ids=np.array(ids);s.cf=np.array(cf);s.D=D;s.nm=len(names);L=s.exp.sum(1).max()
        s.fac=np.array([[d for d in range(dim) for _ in range(r[d])]+[-1]*(L-sum(r)) for r in rows],dtype=np.int64)
        P=[i for i in range(s.n) if s.pats[i]&mask];fam=set()
        def ext(cur,c):
            if not c: fam.add(tuple(cur));return
            for j,x in enumerate(c): ext(cur+[x],[y for y in c[j+1:] if s.pats[x]&s.pats[y]&mask])
        ext([],P);fam=[set(f) for f in fam];fam=[f for f in fam if not any(f<g for g in fam)];s.F=np.zeros((len(fam),s.n))
        for i,f in enumerate(fam): s.F[i,list(f)]=1
        s.pts=np.zeros((0,dim)); s.Ph=None
    def phi(s,X):
        V=np.ones((len(X),len(s.exp)))
        for d in range(s.dim):
            q=s.exp[:,d]
            for e in range(1,q.max()+1): V[:,q>=e]*=X[:,[d]]
        V*=s.cf; return np.asarray(sp.csr_matrix((np.ones(len(s.ids)),(s.ids,np.arange(len(s.ids)))),shape=(s.nm,len(s.ids)))@V.T).T
@njit(cache=True)
def feasc(x,n,pp,F,al):
    for i in range(n):
        if x[i]<0: return False
    for f in range(F.shape[0]):
        t=0.0
        for i in range(n): t+=F[f,i]*x[i]
        if t>al+1e-12: return False
    deg=np.zeros(n)
    for j in range(pp.shape[0]):
        p,q=pp[j];e=x[n+j]
        if e<0: return False
        if p==q:
            if e>x[p]*x[p]/2+1e-14: return False
            deg[p]+=e
        else:
            if e>x[p]*x[q]+1e-14: return False
            deg[p]+=e;deg[q]+=e
    for i in range(n):
        if deg[i]>al*x[i]+1e-12: return False
    return True
@njit(cache=True)
def costS(x,n,pp,rr):
    t=0.0
    for j in range(pp.shape[0]):
        if rr[j]: t+=x[n+j]*(0.5 if pp[j,0]==pp[j,1] else 1.0)
    return t
@njit(cache=True)
def toE(x,n,pp):
    E=np.zeros((n,n))
    for j in range(pp.shape[0]): E[pp[j,0],pp[j,1]]=x[n+j];E[pp[j,1],pp[j,0]]=x[n+j]
    return E
@njit(cache=True)
def climbc(x,n,pp,rr,red,z0,z1,F,al,fac,w,b0,iters,seed,mode):
    """mode 0: raise the best half up to b0 ; mode 1: lower P inside the region.  cost(S)=b0 is kept"""
    np.random.seed(seed);dim=len(x);ne=dim-n; bx=halfmin(x[:n],toE(x,n,pp),n,z0,z1,.5,-1.0); px=pval(x,fac,w) if mode else 0.0; tol=1e-9
    for it in range(iters):
        y=x.copy();st=0.1*10**(-3*np.random.random());u=np.random.random(); rrch=False
        if u<0.45:
            i=np.random.randint(n);j=np.random.randint(n)
            if i==j or red[i]!=red[j]: continue
            t=min(st,y[i]);y[i]-=t;y[j]+=t
            for q in range(ne):
                a,b=pp[q];o=x[a]*x[b]
                if (a==i or a==j or b==i or b==j):
                    if o>1e-14: y[n+q]=x[n+q]/o*y[a]*y[b]
                    if rr[q]: rrch=True
        else:
            for rep in range(1 if u<0.8 else 2):
                q=np.random.randint(ne);a,b=pp[q];cap=y[a]*y[b]*(0.5 if a==b else 1.0);y[n+q]+=st*(2*np.random.random()-1)*cap*6;y[n+q]=min(max(y[n+q],0.0),cap)
                if rr[q]: rrch=True
        if rrch:
            c=costS(y,n,pp,rr)
            if c<=1e-12: continue
            for q in range(ne):
                if rr[q]: y[n+q]*=b0/c
        if mode:
            py=pval(y,fac,w)
            if py>px: continue
        if not feasc(y,n,pp,F,al): continue
        thr=b0-tol if mode else bx
        by=halfmin(y[:n],toE(y,n,pp),n,z0,z1,.5,thr)
        if by<thr: continue
        x=y;bx=by
        if mode: px=py
        elif bx>=b0-tol: break
    return x,bx,px
@njit(cache=True,parallel=True)
def manyc(X,n,pp,rr,red,z0,z1,F,al,fac,w,b0,iters,seed,mode):
    Y=X.copy();B=np.zeros(len(X));V=np.zeros(len(X))
    for i in prange(len(X)):
        y,b,v=climbc(X[i].copy(),n,pp,rr,red,z0,z1,F,al,fac,w,b0,iters,seed+i,mode);Y[i]=y;B[i]=b;V[i]=v
    return Y,B,V
def loadc(N,d,ks,moments_only=False):
    L=[l.split() for l in open(f'{d}/models.txt')];m=len(L);D=dict(N=N,m=m,edges=np.array([int(x[0]) for x in L]),rr=np.array([int(x[1]) for x in L]))
    if not moments_only:
        psd=[];raw=np.fromfile(f'{d}/psd.bin',dtype=np.int32).reshape(-1,4);o=0
        for l in open(f'{d}/psd.txt'):
            k,n,c=map(int,l.split());psd.append((k,n,raw[o:o+c]));o+=c
        D['psd']=reduce_psd(psd,d,m)
        for f in ('eq','loc'):
            t=np.loadtxt(f'{d}/{f}.txt',dtype=int).reshape(-1,3);A=sp.csr_matrix((t[:,2].astype(float),(t[:,0],t[:,1])),shape=(t[:,0].max()+1,m));D[f]=sp.diags(1/np.abs(A).max(axis=1).toarray().ravel())@A
    types=[];raw=np.fromfile(f'{d}/mom.bin',dtype=np.int32).reshape(-1,3);o=0;L=open(f'{d}/mom.txt').read().split('\n');i=0
    while i<len(L) and L[i]:
        a,b=L[i].split('|');a=list(map(int,a.split()));nm,c=map(int,b.split());names=[tuple(map(int,x.split())) for x in L[i+1:i+1+nm]];i+=1+nm;t=raw[o:o+c];o+=c;k=a[0]
        if k in ks: types.append(TypeC(k,a[1:1+k],a[1+k:],names,sp.csr_matrix((t[:,2]/factorial(N),(t[:,0],t[:,1])),shape=(nm,m)),N))
    return D,types
def masterc(D,types,b0,tol=1e-7,rel=0.0):
    m=D['m']
    if 'BL' not in D: D['BL']=ipm.Blocks(D['psd'],m)
    extra=[D['eq'].toarray(),D['rr'][None]/comb(D['N'],2)-2*b0*np.ones((1,m))]; E=np.vstack(extra); E=E/np.abs(E).max(axis=1,keepdims=True)
    neq=sum(t.nm for t in types); nx=len(E); nmu=sum(len(t.pts) for t in types); nr=neq+nx; A=np.zeros((nr+1,m));A[-1]=1;B=np.zeros((nr+1,nmu+2*nr));r=c=0;scl=[];blk=[]
    for t in types:
        sc=np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9);A[r:r+t.nm]=(sp.diags(1/sc)@t.D).toarray()
        if t.Ph is None or len(t.Ph)!=len(t.pts): t.Ph=np.vstack([t.Ph,t.phi(t.pts[len(t.Ph):])]) if t.Ph is not None and len(t.Ph)<len(t.pts) else t.phi(t.pts)
        B[r:r+t.nm,c:c+len(t.pts)]=-t.Ph.T/sc[:,None];blk.append((r,r+t.nm,c,c+len(t.pts)));r+=t.nm;c+=len(t.pts);scl.append(sc)
    A[neq:nr]=E; k=np.arange(nr);B[k,nmu+k]=1;B[k,nmu+nr+k]=-1;b=np.zeros(nr+1);b[-1]=1;cc=np.zeros(B.shape[1]);cc[nmu:]=1
    R=ipm.solve(D['BL'],A,B,b,cc,tol=tol,C=D['loc'],struct=(blk,nmu,nr),rel=rel);P=[];o=0;D['last']=R
    for t,sc in zip(types,scl): P.append(R['lam'][o:o+t.nm]/sc);o+=t.nm
    return R['obj'],np.r_[R['y'],R['u']],P,R['status']
def seedc(t,b0,rng,cnt,al,iters=4000):
    n=t.n;out=[];tries=0
    while len(out)<cnt and tries<30:
        X=[];tries+=1
        while len(X)<4*cnt:
            x=np.zeros(t.dim);a=rng.choice([.4,1,3])
            for c in (0,1): q=t.red==c; x[:n][q]=rng.dirichlet(np.ones(q.sum())*a)/2
            for j,(p,q) in enumerate(t.pairs): x[n+j]=x[p]*x[q]*(.5 if p==q else 1)*rng.random()**rng.choice([.3,1])
            for _ in range(12):
                c=costS(x,n,t.pp,t.rr)
                if c>1e-9: x[n:][t.rr==1]*=b0/c
                if feasc(x,n,t.pp,t.F,al): X.append(x);break
                x[n:]*=.85
        Y,B,_=manyc(np.array(X),n,t.pp,t.rr,t.red,t.z0,t.z1,t.F,al,t.fac,np.zeros(len(t.fac)),b0,iters,int(rng.integers(1<<30)),0); out+=list(Y[B>=b0-1e-9])
    return np.array(out[:cnt]) if out else np.zeros((0,t.dim))
def massc(types,W):
    g={}
    for t,w in zip(types,W): g.setdefault(t.k,[]).append(w)
    return sum(min(v) for v in g.values())
def decidec(D,types,b0,rng,rounds=200,al=0.4,budget=60,seeds=200,log=None,per=90,cap=900,alpha=0.6,its={1:2500,2:4000}):
    T0=time.time()
    for t in types:
        if len(t.pts)<seeds: S=seedc(t,b0,rng,seeds-len(t.pts),al); t.pts=np.vstack([t.pts,S]); t.Ph=None
    if log: print('   seeds',[len(t.pts) for t in types],f'{time.time()-T0:.0f}s',file=log,flush=True)
    C=None;best=(None,-1e9);v=None
    def price(P,X,o):
        W=[];new=0
        for t,p in zip(types,P):
            L=len(t.pts);mu=X[o:o+L];o+=L
            if not L: W.append(0);t.new=np.zeros((0,t.dim));continue
            w=p[t.ids]*t.cf;pv=t.Ph@p;S=np.unique(np.r_[np.argsort(-mu)[:per//3],np.argsort(pv)[:per//3],rng.choice(L,min(L,per//3))])
            Y,B,V=manyc(t.pts[S],t.n,t.pp,t.rr,t.red,t.z0,t.z1,t.F,al,t.fac,w,b0,its[t.k],int(rng.integers(1<<30)),1);W.append(min(0.0,V.min()));g=V<-1e-9;t.new=Y[g];new+=int(g.sum())
            if L>cap: keep=np.zeros(L,bool);keep[np.argsort(pv)[:cap*2//3]]=True;keep[np.argsort(-mu)[:cap//2]]=True;t.pts=t.pts[keep];t.Ph=t.Ph[keep]
        for t in types:
            if len(t.new): t.pts=np.vstack([t.pts,t.new])
        return W,new
    for it in range(rounds):
        t0=time.time();v,x,P,st=masterc(D,types,b0,rel=0.02);dv=D['last']['dobj'];t1=time.time()
        if v<3e-6: return True,x
        if C is None: Ps,vs=P,dv
        else: Ps=[alpha*c+(1-alpha)*p for c,p in zip(C[0],P)];vs=alpha*C[1]+(1-alpha)*dv
        W,new=price(Ps,x,D['m']);L=vs+massc(types,W)
        if L>best[1]: best=(Ps,L);C=(Ps,vs)
        if log: print(f'   b0 {b0:.5f} it {it} obj {v:.3e} cert {best[1]:.2e} (now {L:.2e}) {st} pts {sum(len(t.pts) for t in types)} new {new} master {t1-t0:.1f}s price {time.time()-t1:.1f}s',file=log,flush=True)
        if best[1]>0: return False,(best[0],v,best[1])
        if new<5: W,new=price(P,x,D['m'])
        if time.time()-T0>budget: break
    return None,(best[0],v,best[1])
if __name__=='__main__':
    N=int(sys.argv[1]);d=sys.argv[2];ks=list(map(int,sys.argv[3].split(',')));B0=list(map(float,sys.argv[4].split(',')));bud=float(sys.argv[5]);D,types=loadc(N,d,ks);rng=np.random.default_rng(0)
    print('models',D['m'],'rows',[t.nm for t in types],'max block',max(n for _,n,_ in D['psd']),flush=True)
    for b0 in B0:
        for t in types: t.pts=np.zeros((0,t.dim));t.Ph=None
        T0=time.time();r,inf=decidec(D,types,b0,rng,budget=bud,log=sys.stdout);print(f'COL N={N} k={ks} b0={b0:.5f} feasible={r}',inf[1:] if not r else '',f't={time.time()-T0:.0f}',flush=True)
