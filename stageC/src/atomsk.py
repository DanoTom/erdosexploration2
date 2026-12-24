# Coloured method + optimality of the weights (KKT).  Let w maximise beta(F,.) and b0=beta(F,w).  Then there is a probability
# measure mu on pairs (S,theta), S an optimal half with threshold theta (D<=theta on red, D>=theta on blue), such that
#      E_mu[ theta/2 + 1_S(v) (D_v(S)-theta) ] = 2 b0      for every vertex v with w_v>0.
# Unknowns: y = E_mu y_S (size N) and y' = E_mu theta*y_S (size N-1); y' = tlo*W y + (thi-tlo)*y1, 0<=y1<=W y in every cone sense.
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from atomsc import *; from run6c import readm,down; import itertools
def rcanon(c,a,n,r,memo={}):
    key=(tuple(c),tuple(map(tuple,a)),r)
    if key in memo: return memo[key]
    o=[i for i in range(n) if i!=r];b=None
    for p in itertools.permutations(o):
        p=(r,)+p;k=(tuple(c[i] for i in p),tuple(a[p[i]][p[j]] for i in range(n) for j in range(i)))
        if b is None or k<b: b=k
    memo[key]=b;return b
def kkt_rows(dN,dM,N,W,b0,tlo,thi):
    """returns (EQ, INEQ) on (y,y1): KKT equalities for uncoloured 1-flags of size N-1, threshold inequalities for coloured ones"""
    HN=readm(dN,N);HM=readm(dM,N-1);m,mm=len(HN),len(HM);iu={};ic={};R=dict(guD=[],gux=[],gu=[],cD=[],c=[])
    for h,(c,a) in enumerate(HN):
        for u in range(N):
            if not c[u]: continue
            v=[i for i in range(N) if i!=u];cc=[c[i] for i in v];aa=[[a[i][j] for j in v] for i in v]
            for r in range(N-1):
                if not a[v[r]][u]: continue
                if cc[r]: R['guD'].append((iu.setdefault(rcanon([0]*(N-1),aa,N-1,r),len(iu)),h,1/(N*(N-1))))
                R['cD'].append((ic.setdefault(rcanon(cc,aa,N-1,r),len(ic)),h,1/(N*(N-1))))
    for h,(c,a) in enumerate(HM):
        for r in range(N-1):
            i=iu.setdefault(rcanon([0]*(N-1),a,N-1,r),len(iu));R['gu'].append((i,h,1/(N-1)))
            if c[r]: R['gux'].append((i,h,1/(N-1)))
            R['c'].append((ic.setdefault(rcanon(c,a,N-1,r),len(ic)),h,1/(N-1)))
    f=lambda k,n,q:sp.csr_matrix(([x[2] for x in R[k]],([x[0] for x in R[k]],[x[1] for x in R[k]])),shape=(n,q))
    guD=f('guD',len(iu),m);gux=f('gux',len(iu),mm);gu=f('gu',len(iu),mm);cD=f('cD',len(ic),m);C=f('c',len(ic),mm)
    J=lambda A:sp.hstack([tlo*A@W,(thi-tlo)*A])          # y' in terms of (y,y1)
    Z=lambda A:sp.hstack([A,sp.csr_matrix((A.shape[0],mm))])
    EQ=J(gux)-Z(guD)-.5*J(gu)+2*b0*Z(gu@W); sg=np.array([1.0 if k[0][0] else -1.0 for k in ic])
    return EQ.tocsr(),(sp.diags(sg)@(J(C)-Z(cD))).tocsr()
class TypeK(TypeC):
    """atoms (m,e,tau): moments of size N, then tau * moments of size N-1"""
    def __init__(s,t,t1):
        s.__dict__.update(t.__dict__); assert t.pats==t1.pats and t.pairs==t1.pairs
        s.base=t.dim;s.dim=t.dim+1;s.exp=np.vstack([np.c_[t.exp,np.zeros(len(t.exp),int)],np.c_[t1.exp,np.ones(len(t1.exp),int)]])
        s.ids=np.r_[t.ids,t.nm+t1.ids];s.cf=np.r_[t.cf,t1.cf];s.nm=t.nm+t1.nm;s.D=sp.block_diag([t.D,t1.D]).tocsr();L=s.exp.sum(1).max()
        s.fac=np.array([[d for d in range(s.dim) for _ in range(r[d])]+[-1]*(L-sum(r)) for r in s.exp],dtype=np.int64);s.pts=np.zeros((0,s.dim));s.Ph=None
        s.root=np.array([[p>>i&1 for p in s.pats] for i in range(s.k)]).astype(float);s.rc=np.array(s.col)
def loadk(N,dirs,lev):
    """dirs: {size: directory};  lev: {k: level of its moments}"""
    D,_=loadc(N,dirs[N],[]);D1,_=loadc(N-1,dirs[N-1],[]);W=down(dirs[N],dirs[N-1],N).tocsr();W1=down(dirs[N-1],dirs[N-2],N-1) if any(l<N for l in lev.values()) else None;T=[]
    for k,l in lev.items():
        _,a=loadc(l,dirs[l],[k],moments_only=True);_,b=loadc(l-1,dirs[l-1],[k],moments_only=True)
        for t,t1 in zip(a,b):
            assert t.col==t1.col and t.adj==t1.adj
            if l<N: t.D=(t.D@W).tocsr();t1.D=(t1.D@W1).tocsr()
            T.append(TypeK(t,t1))
    m,mm=D['m'],D1['m'];b=ipm.Blocks(D['psd'],m).b
    for n,hs,X,sc in ipm.Blocks(D1['psd'],mm).b:
        b.append((n,hs+m,X,sc));V=np.tensordot(W[hs].toarray().T,X,1);q=np.where(np.abs(V).sum((1,2))>0)[0];b.append((n,np.r_[q,hs+m],np.concatenate([V[q],-X]),sc))
    BL=type('B',(),{})();BL.m=m+mm;BL.b=b
    return dict(N=N,m=m,mm=mm,W=W,D=D,D1=D1,BL=BL,dirs=dirs),T
def setb0(K,b0,thi=.4,kkt=True):
    N,m,mm,W,D,D1=(K[x] for x in ('N','m','mm','W','D','D1'));tlo=4*b0;Z=lambda A,q:sp.hstack([A,sp.csr_matrix((A.shape[0],q))]);O=lambda A:sp.hstack([sp.csr_matrix((A.shape[0],m)),A])
    EQ,IN=kkt_rows(K['dirs'][N],K['dirs'][N-1],N,W,b0,tlo,thi); cost=lambda D:sp.csr_matrix(D['rr'][None]/comb(D['N'],2)-2*b0)
    eq=[Z(D['eq'],mm),Z(cost(D),mm),O(D1['eq']),O(cost(D1))]+([EQ] if kkt else []);ine=[Z(D['loc'],mm),O(D1['loc']),sp.hstack([D1['loc']@W,-D1['loc']]),sp.hstack([W,-sp.identity(mm)]),IN]
    nr=lambda A:(lambda A:sp.diags(1/np.maximum(np.abs(A).max(axis=1).toarray().ravel(),1e-12))@A)(sp.csr_matrix(A))
    f=lambda L:sp.csr_matrix(sp.vstack([nr(A) for A in L]));g=lambda A:A[np.abs(A).sum(axis=1).A1>1e-12] if hasattr(np.abs(A).sum(axis=1),'A1') else A[np.asarray(np.abs(A).sum(axis=1)).ravel()>1e-12]
    K.update(b0=b0,tlo=tlo,thi=thi,E=g(f(eq)),C=g(f(ine)),neqk=EQ.shape[0])
def masterk(K,types,tol=1e-7,rel=0.0,prox=None,gaptol=0.0):
    M=K['m']+K['mm'];E=K['E'].toarray();nx=len(E);neq=sum(t.nm for t in types);nmu=sum(len(t.pts) for t in types);nr=neq+nx;A=np.zeros((nr+1,M));A[-1,:K['m']]=1;B=np.zeros((nr+1,nmu+2*nr));r=c=0;scl=[];blk=[]
    for t in types:
        sc=np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9);A[r:r+t.nm]=(sp.diags(1/sc)@t.D).toarray();o=len(t.Ph) if t.Ph is not None else 0
        if o!=len(t.pts): t.Ph=np.vstack([t.Ph,t.phi(t.pts[o:])]) if 0<o<len(t.pts) else t.phi(t.pts)
        B[r:r+t.nm,c:c+len(t.pts)]=-t.Ph.T/sc[:,None];blk.append((r,r+t.nm,c,c+len(t.pts)));r+=t.nm;c+=len(t.pts);scl.append(sc)
    A[neq:nr]=E;k=np.arange(nr);B[k,nmu+k]=1;B[k,nmu+nr+k]=-1;b=np.zeros(nr+1);b[-1]=1;cc=np.zeros(B.shape[1]);cc[nmu:]=1
    R=ipm.solve(K['BL'],A,B,b,cc,tol=tol,C=K['C'],struct=(blk,nmu,nr),rel=rel,prox=None if prox is None else (prox[0],prox[1]),gaptol=gaptol);P=[];o=0;R['nmu']=nmu
    for t,sc in zip(types,scl): P.append(R['lam'][o:o+t.nm]/sc);o+=t.nm
    return R,P
@njit(cache=True)
def trange(x,n,pp,red,root,rc,tlo,thi):
    d=np.zeros(n)
    for j in range(pp.shape[0]):
        p,q=pp[j];e=x[n+j]
        if red[q]: d[p]+=e
        if p!=q and red[p]: d[q]+=e
    lo=tlo;hi=thi
    for p in range(n):
        if x[p]>1e-9:
            v=d[p]/x[p]
            if red[p]: lo=max(lo,v)
            else: hi=min(hi,v)
    for i in range(root.shape[0]):
        v=0.0
        for p in range(n):
            if red[p]: v+=root[i,p]*x[p]
        if rc[i]: lo=max(lo,v)
        else: hi=min(hi,v)
    return lo,hi
@njit(cache=True)
def climbk(x,n,pp,rr,red,z0,z1,F,root,rc,al,tlo,thi,fac,w,b0,iters,seed,mode):
    np.random.seed(seed);ne=len(pp);T=n+ne;tol=1e-9;lo,hi=trange(x,n,pp,red,root,rc,tlo,thi)
    bx=min(halfmin(x[:n],toE(x,n,pp),n,z0,z1,.5,-1.0),b0)-.2*max(0.0,lo-hi);px=pval(x,fac,w) if mode else 0.0
    for it in range(iters):
        y=x.copy();st=0.1*10**(-3*np.random.random());u=np.random.random();rrch=False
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
        lo,hi=trange(y,n,pp,red,root,rc,tlo,thi)
        if mode:
            if lo>hi+1e-9: continue
            hi=max(lo,hi);y[T]=(lo-tlo)/(thi-tlo);py=pval(y,fac,w);z=(hi-tlo)/(thi-tlo);s=y[T];y[T]=z;pz=pval(y,fac,w)
            if py<pz: y[T]=s
            else: py=pz
            if py>px: continue
        if not feasc(y,n,pp,F,al): continue
        if mode: thr=b0-tol
        else: thr=bx+.2*max(0.0,lo-hi)
        by=halfmin(y[:n],toE(y,n,pp),n,z0,z1,.5,min(thr,b0-tol))
        if mode:
            if by<thr: continue
            x=y;px=py
        else:
            by=min(by,b0)-.2*max(0.0,lo-hi)
            if by<bx: continue
            x=y;bx=by
            if bx>=b0-tol: break
    if not mode:
        lo,hi=trange(x,n,pp,red,root,rc,tlo,thi);x[T]=(lo+max(hi-lo,0.0)*np.random.random()-tlo)/(thi-tlo)
    return x,bx,px
@njit(cache=True,parallel=True)
def manyk(X,n,pp,rr,red,z0,z1,F,root,rc,al,tlo,thi,fac,w,b0,iters,seed,mode):
    Y=X.copy();B=np.zeros(len(X));V=np.zeros(len(X))
    for i in prange(len(X)):
        y,b,v=climbk(X[i].copy(),n,pp,rr,red,z0,z1,F,root,rc,al,tlo,thi,fac,w,b0,iters,seed+i,mode);Y[i]=y;B[i]=b;V[i]=v
    return Y,B,V
def run(K,t,X,w,iters,rng,mode,al=.4): return manyk(X,t.n,t.pp,t.rr,t.red,t.z0,t.z1,t.F,t.root,t.rc,al,K['tlo'],K['thi'],t.fac,w,K['b0'],iters,int(rng.integers(1<<30)),mode)
def seedk(K,t,rng,cnt,iters=5000,start=None):
    n,b0=t.n,K['b0'];out=[];tries=0
    while len(out)<cnt and tries<12:
        X=[];tries+=1
        if start is not None and tries==1: X=list(start)
        while len(X)<3*cnt:
            x=np.zeros(t.dim);a=rng.choice([.4,1,3])
            for c in (0,1): q=t.red==c;x[:n][q]=rng.dirichlet(np.ones(q.sum())*a)/2
            for j,(p,q) in enumerate(t.pairs): x[n+j]=x[p]*x[q]*(.5 if p==q else 1)*rng.random()**rng.choice([.3,1])
            for _ in range(12):
                c=costS(x,n,t.pp,t.rr)
                if c>1e-9: x[n:-1][t.rr==1]*=b0/c
                if feasc(x,n,t.pp,t.F,.4): X.append(x);break
                x[n:-1]*=.85
        Y,B,_=run(K,t,np.array(X),np.zeros(len(t.fac)),iters,rng,0);out+=list(Y[B>=b0-1e-9])
    return np.array(out) if out else np.zeros((0,t.dim))
def rescalek(t,X,b0):
    Y=[]
    for x in X:
        x=np.r_[x,0.0] if len(x)<t.dim else x.copy();c=costS(x,t.n,t.pp,t.rr)
        if c<=0: continue
        for _ in range(3):
            x[t.n:-1]*=1 if _ else b0/c
            for j,(p,q) in enumerate(t.pairs): x[t.n+j]=min(x[t.n+j],x[p]*x[q]*(.5 if p==q else 1))
            x[t.n:-1][t.rr==1]*=b0/max(costS(x,t.n,t.pp,t.rr),1e-12)
        if feasc(x,t.n,t.pp,t.F,.4): Y.append(x)
    return np.array(Y) if Y else None
def decidek(K,types,rng,budget,seeds=200,per=120,cap=900,its=2500,rounds=400,log=sys.stdout,start=None,save=None,t0=1e-3):
    """proximal bundle method for max_lam f(lam), f(lam)=min_y(...)+sum mass*min_K P : f>0 excludes b0 (numerically: the pricing is a local search)"""
    T0=time.time();best=(None,-1e9);ub=None;tt=t0;lc=None;fc=None;vmin=1
    for i,t in enumerate(types): t.pts=seedk(K,t,rng,seeds,start=start[i] if start else None)[:cap];t.Ph=None
    print('   seeds',[len(t.pts) for t in types],f'{time.time()-T0:.0f}s',file=log,flush=True)
    for it in range(rounds):
        a=time.time();R,P=masterk(K,types,rel=.02) if lc is None else masterk(K,types,prox=(tt,lc),gaptol=gt);dv=R['dobj'];lam=R['lam'][:-1];t1=time.time();W=[];new=0;o=0
        for t,p in zip(types,P):
            L=len(t.pts);mu=R['u'][o:o+L];o+=L;w=p[t.ids]*t.cf;pv=t.Ph@p;S=np.unique(np.r_[np.argsort(-mu)[:per//3],np.argsort(pv)[:per//3],rng.choice(L,min(L,per//3))])
            Y,B,V=run(K,t,t.pts[S],w,its,rng,1);W.append(min(0.0,V.min()));g=V<-1e-9;new+=int(g.sum())
            if L>cap: keep=np.zeros(L,bool);keep[np.argsort(pv)[:cap*2//3]]=True;keep[np.argsort(-mu)[:cap//2]]=True;t.pts=t.pts[keep];t.Ph=t.Ph[keep]
            t.pts=np.vstack([t.pts,Y[g]])
        f=dv+massc(types,W);kind='-'
        if lc is None: lc,fc=lam,f;kind='S'
        else:
            pred=dv-fc                       # model value minus value at the centre (>=0)
            if f>=fc+.1*pred: kind='S';tt=tt/2 if f>=fc+.5*pred else tt;lc,fc=lam,f
            else: tt=min(tt*1.25,1e3) if f<fc-5*pred else tt
            if ub is not None and dv-fc<.15*(ub-fc) and it%2: tt/=2        # steps too short compared with the known gap
        gt=max(1e-8,min(1e-3,.02*max(dv-fc,1e-7)))
        if f>best[1]: best=(P,f)
        slack=R['u'][R['nmu']:].sum()
        print(f'   b0 {K["b0"]:.5f} it {it} model {dv:.3e} f {f:.2e} best {best[1]:.2e} {kind} t {tt:.1e} slack {slack:.2e} {R["status"]}/{R["it"]} pts {sum(len(t.pts) for t in types)} new {new} master {t1-a:.1f}s price {time.time()-t1:.1f}s T {time.time()-T0:.0f}',file=log,flush=True)
        if save and it%5==4: pickle.dump(dict(b0=K['b0'],pts=[t.pts for t in types],y=R['y'],best=best),open(save,'wb'))
        if best[1]>0: return False,R,best
        if it%5==4:                          # is the restricted primal already feasible?
            R0,_=masterk(K,types,rel=.02);ub=R0['obj'];print(f'      primal value {R0["obj"]:.3e}',file=log,flush=True)
            if ub<1e-5: return True,R0,best
        if time.time()-T0>budget: break
    return None,R,best
if __name__=='__main__':
    # atomsk.py prefix N k:level,k:level b0 budget out [inpool] ; env KKT=0 switches the KKT equalities off
    pre,N,lev,b0,bud,out=sys.argv[1],int(sys.argv[2]),{int(x.split(':')[0]):int(x.split(':')[1]) for x in sys.argv[3].split(',')},float(sys.argv[4]),float(sys.argv[5]),sys.argv[6]
    K,T=loadk(N,{n:f'{pre}{n}' for n in range(N-2,N+1)},lev);setb0(K,b0,kkt=os.environ.get('KKT','1')=='1');rng=np.random.default_rng(int(b0*1e6))
    print('models',K['m'],K['mm'],'rows',[t.nm for t in T],'eq',K['E'].shape[0],'kkt',K['neqk'],'ineq',K['C'].shape[0],flush=True);st=None
    if len(sys.argv)>7: st=[rescalek(t,X[rng.permutation(len(X))[:600]],b0) for t,X in zip(T,pickle.load(open(sys.argv[7],'rb'))['pts'])]
    r,R,best=decidek(K,T,rng,bud,cap=int(os.environ.get('CAP','900')),per=int(os.environ.get('PER','120')),start=st,save=out);pickle.dump(dict(b0=b0,res=r,pts=[t.pts for t in T],y=R['y'],best=best),open(out,'wb'));print(f'KKT N={N} {lev} b0={b0:.5f} feasible={r} cert={best[1]:.3e}',flush=True)
