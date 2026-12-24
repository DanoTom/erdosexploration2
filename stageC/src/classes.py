# Uncoloured method with COARSE root types: the adjacency patterns of a k-tuple of roots are grouped into r<=4 classes
# (any function of the pattern invariant under the automorphisms of the root graph).  A point is (m_c, e_cd): class masses and
# ordered edge densities.  In a counterexample every half constant on classes costs >= b0.  Everything has few dimensions.
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from atoms import load,lift,pval,reduce_psd; import ipm,time,pickle,numpy as np,scipy.sparse as sp
from math import factorial; from itertools import permutations,product; from collections import Counter
from numba import njit,prange; from scipy.optimize import linprog
REG=os.environ.get('REG')=='1'
@njit(cache=not REG)
def qpmin(m,E,r,h,stop):
    """min of (1/2) s'Es over s in [0,1]^r, m.s=h : stationary points of all faces (each is a feasible half, so the value is never too low)"""
    best=1e9;S=3**r;st=np.zeros(r,np.int64);F=np.zeros(r,np.int64);M=np.zeros((r+1,r+2));s=np.zeros(r)
    for z in range(S):
        q=z;f=0;t=h
        for c in range(r):
            st[c]=q%3;q//=3
            if st[c]==2: F[f]=c;f+=1
            elif st[c]==1: t-=m[c]
        if f==0:
            if abs(t)>1e-12: continue
            for c in range(r): s[c]=st[c]
        else:
            if t<-1e-12: continue
            tot=0.0;tiny=False
            for a in range(f):
                tot+=m[F[a]]
                if m[F[a]]<1e-11: tiny=True
            if tiny or tot<t-1e-12: continue
            for c in range(r): s[c]=1.0 if st[c]==1 else 0.0
            if f==1: s[F[0]]=t/m[F[0]]
            else:
                n=f+1
                for a in range(f):
                    g=0.0
                    for c in range(r):
                        if st[c]==1: g+=E[F[a],c]
                    for b in range(f): M[a,b]=E[F[a],F[b]]
                    M[a,f]=-m[F[a]];M[a,n]=-g;M[f,a]=m[F[a]]
                M[f,f]=0;M[f,n]=t;sing=False
                for i in range(n):
                    p=i
                    for j in range(i+1,n):
                        if abs(M[j,i])>abs(M[p,i]): p=j
                    if abs(M[p,i])<1e-13: sing=True;break
                    if p!=i:
                        for c in range(n+1): x=M[i,c];M[i,c]=M[p,c];M[p,c]=x
                    for j in range(n):
                        if j!=i and M[j,i]!=0:
                            x=M[j,i]/M[i,i]
                            for c in range(i,n+1): M[j,c]-=x*M[i,c]
                if sing: continue
                bad=False
                for a in range(f):
                    s[F[a]]=M[a,n]/M[a,a]
                    if not(-1e-12<=s[F[a]]<=1+1e-12): bad=True;break
                if bad: continue
        v=0.0
        for a in range(r):
            for b in range(r): v+=E[a,b]*s[a]*s[b]
        v*=.5
        if v<best:
            best=v
            if best<stop: return best
    return best
@njit(cache=True)
def stat(m,E,r,h,lim):
    """all stationary halves with value<lim: rows (v, s_1..s_r, lambda); lambda = marginal cost per unit of mass"""
    S=3**r;out=np.zeros((S,r+2));no=0;st=np.zeros(r,np.int64);F=np.zeros(r,np.int64)
    for z in range(S):
        q=z;f=0;t=h
        for c in range(r):
            st[c]=q%3;q//=3
            if st[c]==2: F[f]=c;f+=1
            elif st[c]==1: t-=m[c]
        if f==0 or t<-1e-12: continue
        mf=0.0;tiny=False
        for a in range(f):
            mf+=m[F[a]]
            if m[F[a]]<1e-10: tiny=True
        if tiny or mf<t-1e-12: continue
        s=np.zeros(r)
        for c in range(r): s[c]=1.0 if st[c]==1 else 0.0
        if f==1: s[F[0]]=t/m[F[0]]
        else:
            M=np.zeros((f+1,f+1));b=np.zeros(f+1)
            for a in range(f):
                for c in range(r):
                    if st[c]==1: b[a]-=E[F[a],c]
                for d in range(f): M[a,d]=E[F[a],F[d]]
                M[a,f]=-m[F[a]];M[f,a]=m[F[a]]
            b[f]=t
            if abs(np.linalg.det(M))<1e-14: continue
            u=np.linalg.solve(M,b);bad=False
            for a in range(f):
                s[F[a]]=u[a]
                if not(-1e-10<=u[a]<=1+1e-10): bad=True
            if bad: continue
        Es=E@s;v=.5*(s@Es)
        if v<lim: out[no,0]=v;out[no,1:r+1]=s;out[no,r+1]=Es[F[0]]/m[F[0]];no+=1
    return out[:no]
def toEq(t,x):
    E=np.zeros((t.r,t.r));E[t.pp[:,0],t.pp[:,1]]=x[t.r:];E[t.pp[:,1],t.pp[:,0]]=x[t.r:];return E
def grad(t,x,w):
    g=np.zeros(t.dim);V=[]
    for d in range(t.dim):
        q=t.exp[:,d];k=np.where(q>0)[0]
        if len(k):
            ex=t.exp[k].copy();ex[:,d]-=1;g[d]=(w[k]*q[k]*np.prod(np.where(ex>0,x[None]**ex,1.0),axis=1)).sum()
    return g
def slp(t,x,w,b0,al,rlo,rhi,its=25,rad=.05):
    """sequential linear programming inside K from a feasible x; returns a feasible point with smaller P"""
    r=t.r;ne=len(t.pairs);px=pval(x,t.fac,w);H=highs_lp
    dg=np.zeros((r,ne));ro=np.zeros(ne)
    for j,(p,q) in enumerate(t.pairs): dg[p,j]=1;dg[q,j]=1;ro[j]=1 if p==q else 2
    for it in range(its):
        m=x[:r];e=x[r:];A=[];b=[]
        for row in stat(m,toEq(t,x),r,.5,b0+max(.02*rad/.05,1e-4)):
            v,s,la=row[0],row[1:r+1],row[r+1];c=np.r_[-la*s,[(.5 if p==q else 1)*s[p]*s[q] for p,q in t.pairs]];A.append(-c);b.append(v-b0)
        for j,(p,q) in enumerate(t.pairs):       # e <= cap(m), linearised (bilinear)
            c=np.zeros(t.dim);c[r+j]=1;k=.5 if p==q else 1;c[p]-=k*m[q];c[q]-=k*m[p];A.append(c);b.append(k*m[p]*m[q]-e[j])
        for i in range(r):
            a_=rhi if REG else al;c=np.r_[np.zeros(r),dg[i]];c[i]=-a_;A.append(c);b.append(a_*m[i]-dg[i]@e)
            if REG: c=-np.r_[np.zeros(r),dg[i]];c[i]=rlo;A.append(c);b.append(dg[i]@e-rlo*m[i])
        for G,g in zip(t.G,t.g): A.append(np.r_[G,np.zeros(ne)]);b.append(g-G@m)
        A.append(np.r_[np.zeros(r),ro]);b.append(rhi-ro@e);A.append(np.r_[np.zeros(r),-ro]);b.append(ro@e-rlo)
        sc=np.r_[np.full(r,rad),[rad*max(m[p]*m[q],.02) for p,q in t.pairs]]
        z=H(grad(t,x,w),np.array(A),np.maximum(np.array(b),0),np.r_[np.ones(r),np.zeros(ne)],np.maximum(-sc,-x),sc)
        if z is None: break
        ok=False;step=1.0
        for k in range(4):
            y=np.maximum(x+step*z,0);y[:r]/=y[:r].sum()
            for j,(p,q) in enumerate(t.pairs): y[r+j]=min(y[r+j],y[p]*y[q]*(.5 if p==q else 1))
            bv=qpmin(y[:r],toEq(t,y),r,.5,-1.0)
            if bv<b0: y[r:]*=(1+1e-12)*b0/max(bv,1e-9)     # cost is linear in e: rescale to be feasible again
            if feasq(y,r,t.pp,t.G,t.g,al,rlo,rhi) and qpmin(y[:r],toEq(t,y),r,.5,-1.0)>=b0-1e-13:
                py=pval(y,t.fac,w)
                if py<px-1e-12: ok=True;break
            step/=3
        if ok:
            d=px-py;x,px=y,py
            if k==0: rad=min(rad*1.5,.2)
            elif d<1e-9*max(1,abs(px)): break
        else:
            rad/=4
            if rad<1e-7: break
    return x,px
import highspy
_H=highspy.Highs();_H.setOptionValue('output_flag',False);_H.setOptionValue('threads',1)
def highs_lp(c,A,b,aeq,lb,ub,beq=0.0):
    n=len(c);M=np.vstack([A,aeq]);k=len(b);lp=highspy.HighsLp();lp.num_col_=n;lp.num_row_=k+1;lp.col_cost_=np.asarray(c,float);lp.col_lower_=lb;lp.col_upper_=ub;lp.row_lower_=np.r_[np.full(k,-highspy.kHighsInf),beq];lp.row_upper_=np.r_[b,beq]
    S=sp.csr_matrix(M);lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise;lp.a_matrix_.start_=S.indptr;lp.a_matrix_.index_=S.indices;lp.a_matrix_.value_=S.data
    _H.passModel(lp);_H.run()
    if _H.getModelStatus()!=highspy.HighsModelStatus.kOptimal: return None
    return np.array(_H.getSolution().col_value)
def epoly(t,m,al,rlo,rhi):
    """linear constraints A e <= b on the edge densities for fixed class masses m (halves excluded)"""
    r=t.r;ne=len(t.pairs);A=[];b=[];ro=np.array([1. if p==q else 2. for p,q in t.pairs])
    for i in range(r):
        d=np.array([1. if i in pq else 0. for pq in t.pairs]);A.append(d);b.append((rhi if REG else al)*m[i])
        if REG: A.append(-d);b.append(-rlo*m[i])
    A+=[ro,-ro];b+=[rhi,-rlo];return np.array(A),np.array(b),np.array([m[p]*m[q]*(.5 if p==q else 1) for p,q in t.pairs])
def emin(t,m,c,b0,al,rlo,rhi,cuts=25):
    """min c.e over the slice of K_{b0} at m, by cutting planes (each half is linear in e).  Returns e or None (slice empty)"""
    A,b,cap=epoly(t,m,al,rlo,rhi);A=list(A);b=list(b);ne=len(cap)
    for k in range(cuts):
        e=highs_lp(c,np.array(A),np.array(b),np.zeros(ne),np.zeros(ne),cap)
        if e is None: return None
        S=stat(m,toEq(t,np.r_[m,e]),t.r,.5,b0-1e-10)
        if not len(S): return e
        for row in S[np.argsort(S[:,0])[:6]]:
            s=row[1:t.r+1];A.append(-np.array([(.5 if p==q else 1)*s[p]*s[q] for p,q in t.pairs]));b.append(-b0*(1+1e-9)-1e-12)
    return None
def mrand(t,rng):
    """random class masses in the polytope G m <= g"""
    V=[]
    for _ in range(rng.integers(1,t.r+2)):
        v=highs_lp(rng.normal(size=t.r),t.G,t.g,np.ones(t.r),np.zeros(t.r),np.ones(t.r),1.0)
        if v is None: return None
        V.append(v)
    return rng.dirichlet(np.ones(len(V))*rng.choice([.5,2]))@np.array(V)
def lpseed(t,b0,rng,cnt,al,rlo,rhi,w=None,tmax=40):
    """points of K_{b0}: random m, then e minimises the current polynomial (w given) or a random direction"""
    X=[];T0=time.time();tried=0
    while len(X)<cnt and time.time()-T0<tmax:
        tried+=1;m=mrand(t,rng)
        if m is None: break
        m=np.maximum(m,0);cap=epoly(t,m,al,rlo,rhi)[2];e=emin(t,m,rng.normal(size=len(cap))/np.maximum(cap,1e-3),b0,al,rlo,rhi)
        if e is None: continue
        if w is not None:
            for _ in range(3):
                e2=emin(t,m,grad(t,np.r_[m,e],w)[t.r:],b0,al,rlo,rhi)
                if e2 is None or pval(np.r_[m,e2],t.fac,w)>=pval(np.r_[m,e],t.fac,w)-1e-12: break
                e=e2
        X.append(np.r_[m,e])
    t.hit=len(X)/max(tried,1);return np.array(X).reshape(-1,t.dim)
def reprice(t,w,b0,rng,X,al,rlo,rhi,climb=2500,polish=8):
    """local search from X, then SLP on the best distinct results"""
    Y,B,V=manyq(X,t.r,t.pp,t.G,t.g,al,rlo,rhi,t.fac,w,b0,climb,int(rng.integers(1<<30)),1);o=np.argsort(V);sel=[]
    for i in o:
        if all(np.abs(Y[i]-Y[j]).max()>.02 for j in sel): sel.append(i)
        if len(sel)>=polish: break
    Z=[slp(t,Y[i].copy(),w,b0,al,rlo,rhi) for i in sel];return np.vstack([Y,[z[0] for z in Z]]),np.r_[V,[z[1] for z in Z]]
class CType:
    def __init__(s,t,cls,al=.4,name=''):
        """t: fine Type; cls: function pattern(bitmask)->class label"""
        s.name=name;s.k=t.k;s.adj=t.adj;lab=[cls(p) for p in t.pats];L=sorted(set(lab));s.r=len(L);s.n=s.r;cid=[L.index(x) for x in lab];pat2c={p:c for p,c in zip(t.pats,cid)};s.labels=L
        s.inner=[any(p&q==0 for p in t.pats for q in t.pats if pat2c[p]==c and pat2c[q]==c) for c in range(s.r)]
        s.pairs=[(c,d) for c in range(s.r) for d in range(c,s.r) if any((p&q)==0 for p in t.pats for q in t.pats if pat2c[p]==c and pat2c[q]==d)];s.pp=np.array(s.pairs);ix={x:i for i,x in enumerate(s.pairs)};s.dim=s.r+len(s.pairs)
        # coarse names from fine names (t.names kept by loadf).  A name is an orbit under the automorphisms of the root graph,
        # which may permute the classes: the polynomial of a name sums over the distinct images.
        auts=[a for a in permutations(range(t.k)) if all(((t.adj[i]>>j)&1)==((t.adj[a[i]]>>a[j])&1) for i in range(t.k) for j in range(t.k))]
        acts=set()
        for a in auts:
            im={p:sum(1<<a[i] for i in range(t.k) if p>>i&1) for p in t.pats};g=[set() for _ in range(s.r)]
            for p in t.pats: g[pat2c[p]].add(pat2c[im[p]])
            assert all(len(x)==1 for x in g),'classes are not permuted by the automorphisms';acts.add(tuple(min(x) for x in g))
        canon=lambda ed,sg:min((tuple(sorted(tuple(sorted((g[x],g[y]))) for x,y in ed)),tuple(sorted(g[x] for x in sg))) for g in acts)
        cn={};rows=[]
        for nm in t.names:
            ed=[(pat2c[(x-1000)//32],pat2c[(x-1000)%32]) for x in nm if x>=1000];sg=[pat2c[x] for x in nm if x<1000];rows.append(cn.setdefault(canon(ed,sg),len(cn)))
        s.nm=len(cn);s.D=(sp.csr_matrix((np.ones(len(rows)),(rows,np.arange(len(rows)))),shape=(s.nm,len(rows)))@t.D).tocsr();s.mono=list(cn);s.rows=np.array(rows);ex=[];ids=[];cf=[]
        for (e0,s0),i in cn.items():
            for ed,sg in {(tuple(sorted(tuple(sorted((g[x],g[y]))) for x,y in e0)),tuple(sorted(g[x] for x in s0))) for g in acts}:
                c=float(factorial(len(ed)));q0=[0]*s.dim
                for x,q in Counter(ed).items(): q0[s.r+ix[x]]+=q;c*=(2.0**q if x[0]!=x[1] else 1.0)/factorial(q)
                c*=factorial(len(sg))
                for x,q in Counter(sg).items(): q0[x]+=q;c/=factorial(q)
                ex.append(q0);ids.append(i);cf.append(c)
        s.exp=np.array(ex,dtype=np.int64);s.ids=np.array(ids);s.cf=np.array(cf);s.S=sp.csr_matrix((np.ones(len(ids)),(s.ids,np.arange(len(ids)))),shape=(s.nm,len(ids)))
        M=s.exp.sum(1).max();s.fac=np.array([[d for d in range(s.dim) for _ in range(q[d])]+[-1]*(M-sum(q)) for q in s.exp],dtype=np.int64)
        # linear constraints G m<=g implied by "every independent set has mass <= al" (intersecting families of patterns)
        A=[f for f in t.F];G=[];g=[]
        for d in product(range(3),repeat=s.r):
            if not any(d) or min(d)>0: continue
            R=linprog([-d[c] for c in cid],A_ub=A,b_ub=[al]*len(A),A_eq=[[1]*len(cid)],b_eq=[1],bounds=[(0,None)]*len(cid),method='highs')
            if -R.fun<max(d)-1e-9: G.append(d);g.append(-R.fun)
        if REG:
            rl,rh=float(os.environ['RLO']),float(os.environ['RHI']);orbs={frozenset(a[i] for a in auts) for i in range(t.k)}
            for O in orbs:
                h={}
                for p,c in pat2c.items(): h.setdefault(c,set()).add(sum(p>>i&1 for i in O))
                if all(len(v)==1 for v in h.values()): d=np.array([min(h[c]) for c in range(s.r)],float);G+=[d,-d];g+=[len(O)*rh,-len(O)*rl]
        s.G=np.array(G,float).reshape(-1,s.r);s.g=np.array(g,float);s.pts=np.zeros((0,s.dim));s.b=np.zeros(0);s.Ph=None
    def phi(s,X):
        V=np.ones((len(X),len(s.exp)))
        for d in range(s.dim):
            q=s.exp[:,d]
            for e in range(1,q.max()+1): V[:,q>=e]*=X[:,[d]]
        return np.asarray(s.S@(V*s.cf).T).T
@njit(cache=not REG)
def feasq(x,r,pp,G,g,al,rlo,rhi):
    for i in range(r):
        if x[i]<0: return False
    for f in range(len(g)):
        t=0.0
        for i in range(r): t+=G[f,i]*x[i]
        if t>g[f]+1e-12: return False
    deg=np.zeros(r);tot=0.0
    for j in range(pp.shape[0]):
        p,q=pp[j];e=x[r+j]
        if e<0: return False
        if p==q:
            if e>x[p]*x[p]/2+1e-15: return False
            deg[p]+=e;tot+=e
        else:
            if e>x[p]*x[q]+1e-15: return False
            deg[p]+=e;deg[q]+=e;tot+=2*e
    for i in range(r):
        if deg[i]>al*x[i]+1e-12: return False
        if REG and (deg[i]>rhi*x[i]+1e-12 or deg[i]<rlo*x[i]-1e-12): return False
    return rlo-1e-12<=tot<=rhi+1e-12
@njit(cache=not REG)
def climbq(x,r,pp,G,g,al,rlo,rhi,fac,w,b0,iters,seed,mode):
    np.random.seed(seed);ne=pp.shape[0];E=np.zeros((r,r));px=pval(x,fac,w) if mode else 0.0
    for q in range(ne): E[pp[q,0],pp[q,1]]=x[r+q];E[pp[q,1],pp[q,0]]=x[r+q]
    bx=qpmin(x[:r],E,r,.5,-1.0)
    for it in range(iters):
        y=x.copy();st=0.1*10**(-4*np.random.random());u=np.random.random()
        if u<0.4:
            i=np.random.randint(r);j=np.random.randint(r)
            if i==j: continue
            t=min(st,y[i]);y[i]-=t;y[j]+=t
            if np.random.random()<.7:
                for q in range(ne):
                    a,b=pp[q];o=x[a]*x[b]
                    if o>1e-14: y[r+q]=x[r+q]/o*y[a]*y[b]
        else:
            for rep in range(1 if u<0.7 else 2 if u<.9 else 3):
                q=np.random.randint(ne);a,b=pp[q];cap=y[a]*y[b]*(0.5 if a==b else 1.0);y[r+q]+=st*(2*np.random.random()-1)*cap*6;y[r+q]=min(max(y[r+q],0.0),cap)
        if mode:
            py=pval(y,fac,w)
            if py>px: continue
        if not feasq(y,r,pp,G,g,al,rlo,rhi): continue
        for q in range(ne): E[pp[q,0],pp[q,1]]=y[r+q];E[pp[q,1],pp[q,0]]=y[r+q]
        thr=b0 if mode else bx;by=qpmin(y[:r],E,r,.5,thr)
        if by<thr: continue
        x=y;bx=by
        if mode: px=py
        elif bx>=b0: break
    return x,bx,px
@njit(cache=not REG,parallel=True)
def manyq(X,r,pp,G,g,al,rlo,rhi,fac,w,b0,iters,seed,mode):
    Y=X.copy();B=np.zeros(len(X));V=np.zeros(len(X))
    for i in prange(len(X)):
        y,b,v=climbq(X[i].copy(),r,pp,G,g,al,rlo,rhi,fac,w,b0,iters,seed+i,mode);Y[i]=y;B[i]=b;V[i]=v
    return Y,B,V
def seedq(t,b0,rng,cnt,al,rlo,rhi):
    out=[];ob=[]
    for tries in range(15):
        X=[];tt0=time.time()
        while len(X)<2*cnt and time.time()-tt0<20:
            x=np.zeros(t.dim);x[:t.r]=rng.dirichlet(np.ones(t.r)*rng.choice([.3,1,3]))
            if rng.random()<.45: x[:t.r]*=rng.random(t.r)<.6;x[:t.r]/=max(x[:t.r].sum(),1e-300)      # faces of the simplex
            if x[:t.r].sum()<.5: continue
            c=rng.choice([1,.6,.3])
            if len(t.g) and (t.G@x[:t.r]>t.g).any(): continue
            for j,(p,q) in enumerate(t.pairs): x[t.r+j]=x[p]*x[q]*(.5 if p==q else 1)*(1-c*rng.random())
            rt=2*x[t.r:].sum()-sum(x[t.r+j] for j,(p,q) in enumerate(t.pairs) if p==q)
            if rt>0: x[t.r:]*=(rlo+(rhi-rlo)*rng.random())/rt
            for j,(p,q) in enumerate(t.pairs): x[t.r+j]=min(x[t.r+j],x[p]*x[q]*(.5 if p==q else 1))
            for _ in range(12):
                if feasq(x,t.r,t.pp,t.G,t.g,al,rlo,rhi): X.append(x);break
                x[t.r:]*=.85
        if not X: continue
        Y,B,_=manyq(np.array(X),t.r,t.pp,t.G,t.g,al,rlo,rhi,t.fac,np.zeros(len(t.fac)),b0,6000,int(rng.integers(1<<30)),0);ok=B>=b0;out+=list(Y[ok]);ob+=list(B[ok])
        if len(out)>=cnt: break
    return np.array(out[:cnt]).reshape(-1,t.dim),np.array(ob[:cnt])
def classmasses(types,W,rlo,rhi=.4):
    """lower bound of sum mass*w (w<=0).  .mass: a number (upper bound), or 'e'/'n' = probability rho / 1-rho of an edge / non-edge"""
    c=lambda rho:sum((rho if t.mass=='e' else 1-rho if t.mass=='n' else t.mass)*w for t,w in zip(types,W))
    return min(c(rlo),c(rhi))
GR=dict(edge3=lambda p:bin(p).count('1'))
def coarse2k2(p): return (1 if p&9 else 0)+(1 if p&6 else 0)      # root edges 0-3 and 1-2
def build(spec):
    """spec: list of (N,dir,[(k,index,clsname,cls,group,mass)...]); the first entry carries the models"""
    out=[]
    for i,(N,d,L) in enumerate(spec):
        Di,T=loadf(N,d)
        if i==0: D,N0,d0=Di,N,d
        S=[]
        for sel,name,cls,group,mass in L:
            c=[t for t in T if sel(t)];assert len(c)==1,(name,[(t.k,t.adj) for t in T]);q=CType(c[0],cls,name=name);q.group,q.mass=group,mass;S.append(q)
        out+=S if i==0 else lift(S,d0,N0,D['m'])
    return D,out
def loadf(N,d):
    D,T=load(N,d,range(1,9));L=open(f'{d}/mom.txt').read().split('\n');i=0;j=0
    while i<len(L) and L[i]: nm=int(L[i].split('|')[1].split()[0]);T[j].names=[tuple(map(int,x.split())) for x in L[i+1:i+1+nm]];j+=1;i+=1+nm
    return D,T
ident=lambda p:p
is2k2=lambda t:t.k==4 and list(t.adj)==[8,4,2,1]
V1=(lambda t:t.k==1,'v',ident,None,1.0)
E2=(lambda t:t.k==2 and t.adj[1]==1,'edge',ident,None,'e')
N2=(lambda t:t.k==2 and t.adj[1]==0,'nonedge',ident,None,'n')
M2=(is2k2,'2K2/3',coarse2k2,None,.16)                 # both root pairs are edges: probability rho^2<=0.16
def orb(adj):
    k=len(adj);auts=[a for a in permutations(range(k)) if all(((adj[i]>>j)&1)==((adj[a[i]]>>a[j])&1) for i in range(k) for j in range(k))]
    return lambda p:min(sum(1<<a[i] for i in range(k) if p>>i&1) for a in auts)
cnt=lambda p:bin(p).count('1')
is_=lambda *adj:(lambda t:list(t.adj)==list(adj))
P3=(is_(4,4,3),'P3',orb((4,4,3)),None,.16)            # path a-c-b: probability E d(c)^2 minus nothing <= 0.4^2
I3=(is_(0,0,0),'3K1',cnt,None,1.0)
KE=(is_(0,4,2),'K1+K2',orb((0,4,2)),None,.4)
I4=(is_(0,0,0,0),'4K1',cnt,None,1.0)
P3f=(is_(4,4,3),'P3fine',ident,None,.16)
I3=(is_(0,0,0),'3K1',cnt,None,1.0)
S13=(is_(8,8,8,7),'K13',orb((8,8,8,7)),None,.064)       # E d(c)^3 <= 0.4^3
I4o=(is_(0,0,0,0),'4K1',cnt,None,1.0)
MK=(is_(0,0,8,4),'2K1+K2',lambda p:(1 if p&12 else 0)*2+(1 if p&3 else 0),None,.4)
SPECS={'8e':[(8,'b8',[V1,E2,N2,M2,P3f,KE,I3,I4o,S13,MK])],'8f':[(8,'b8',[V1,E2,N2,M2,P3,KE,I3])],'7a':[(7,'a7',[V1,E2,N2,M2,P3])],'7b':[(7,'a7',[V1,E2,N2,M2,P3,I3])],'7c':[(7,'a7',[V1,E2,N2,M2,P3,I3,KE,I4])],
 '8b':[(8,'v8',[M2,P3,I3]),(7,'a7',[V1,E2,N2])],'8c':[(8,'v8',[M2,P3]),(7,'a7',[V1,E2,N2,I3])],'8d':[(8,'v8',[M2,P3,V1,E2]),(7,'a7',[N2,I3])],'6':[(6,'v6',[V1,E2,N2,M2])],'7':[(7,'v7',[V1,E2,N2,M2])],'8':[(8,'z8',[M2]),(7,'x7a',[V1,E2,N2])]}
def masterq(D,types,rel=0.0,prox=None,gaptol=0.0):
    from bundleu import masterb
    return masterb(D,types,rel=rel,prox=prox,gaptol=gaptol)
def decideq(D,types,b0,rng,budget,al=.4,rhi=.4,seeds=250,per=120,cap=900,rounds=2000,log=sys.stdout,save=None,t0=1e-3,center=None,its=2500,stop=True):
    T0=time.time();best=(None,-1e9,None);ub=None;tt=t0;lc,fc=center if center is not None else (None,None);gt=1e-5;rlo=max(8*b0,float(os.environ.get('RLO','0')));rhi=min(rhi,float(os.environ.get('RHI','1')))      # one graph has ONE edge density: split its range
    for t in types:
        ok=t.b>=b0-1e-12;t.pts,t.b=t.pts[ok],t.b[ok]
        if len(t.pts)<seeds: X=lpseed(t,b0,rng,seeds-len(t.pts),al,rlo,rhi);t.pts=np.vstack([t.pts,X]);t.b=np.r_[t.b,np.full(len(X),b0)]
        t.ex=t.pts[-seeds:].copy();t.Ph=None
        if len(t.pts)==0: print('   ',t.name,'NO point of K found: every slice tried is empty',file=log,flush=True);return False,None,best
    print('   seeds',[len(t.pts) for t in types],f'{time.time()-T0:.0f}s',file=log,flush=True)
    for it in range(rounds):
        a=time.time();R,P=masterq(D,types,rel=.02) if lc is None else masterq(D,types,prox=(tt,lc),gaptol=gt);dv=R['dobj'];lam=R['lam'][:-1];t1=time.time();W=[];new=0;o=0
        for t,p in zip(types,P):
            L=len(t.pts);mu=R['u'][o:o+L];o+=L;w=p[t.ids]*t.cf;pv=t.Ph@p;S=np.unique(np.r_[np.argsort(-mu)[:per//3],np.argsort(pv)[:per//3],rng.choice(L,min(L,per//3))])
            X=np.vstack([t.pts[S],t.ex[rng.choice(len(t.ex),min(len(t.ex),per))]]);X=np.vstack([X,lpseed(t,b0,rng,40,al,rlo,rhi,w,2.0)]);Y,V=reprice(t,w,b0,rng,X,al,rlo,rhi,its);B=np.full(len(Y),b0);W.append(min(0.0,V.min()));g=V<-1e-10;new+=int(g.sum())
            if L>cap: keep=np.zeros(L,bool);keep[np.argsort(pv)[:cap*2//3]]=True;keep[np.argsort(-mu)[:cap//2]]=True;t.pts,t.b,t.Ph=t.pts[keep],t.b[keep],t.Ph[keep]
            t.pts=np.vstack([t.pts,Y[g]]);t.b=np.r_[t.b,B[g]]
        f=dv+classmasses(types,W,rlo,rhi);kind='-'
        if lc is None: lc,fc=lam,f;kind='S'
        else:
            pred=dv-fc
            if f>=fc+.1*pred: kind='S';tt=tt/2 if f>=fc+.5*pred else tt;lc,fc=lam,f
            else:
                tt=min(tt*1.25,1e3) if f<fc-5*pred else tt
                if ub is not None and pred<.15*(ub-fc) and it%2: tt/=2
        gt=max(1e-8,min(1e-3,.02*max(dv-fc,1e-7)))
        if f>best[1] and f>0:                # confirm with a heavy search before believing it
            W2=[];nh=0
            for i,(t,p) in enumerate(zip(types,P)):
                Y,V=reprice(t,p[t.ids]*t.cf,b0,rng,np.vstack([t.ex,t.pts[-4000:],lpseed(t,b0,rng,800,al,rlo,rhi,p[t.ids]*t.cf,15.0)]),al,rlo,rhi,3000,60);W2.append(min(W[i],V.min()));q=np.argsort(V)[:200];q=q[V[q]<-1e-10];t.pts=np.vstack([t.pts,Y[q]]);t.b=np.r_[t.b,np.full(len(q),b0)];nh+=len(q)
            f2=dv+classmasses(types,W2,rlo,rhi);print(f'      heavy check: f {f:.3e} -> {f2:.3e}  W {np.round(W2,5)}',file=log,flush=True);f=f2;W=W2
            if kind=='S': fc=f2
        if f>best[1]: best=(P,f,W)
        if it%5==0 or best[1]>0 or it<3: print(f'   b0 {b0:.5f} it {it} model {dv:.3e} f {f:.2e} best {best[1]:.2e} {kind} t {tt:.1e} W {np.round(W,5)} {R["status"]}/{R["it"]} pts {[len(t.pts) for t in types]} new {new} master {t1-a:.1f}s price {time.time()-t1:.1f}s T {time.time()-T0:.0f}',file=log,flush=True)
        if save and it%5==4: pickle.dump(dict(b0=b0,pts=[(t.pts,t.b) for t in types],y=R['y'],best=best,center=(lc,fc)),open(save,'wb'))
        if best[1]>0 and stop: return False,R,best
        if it%5==4:
            R0,_=masterq(D,types,rel=.02);ub=R0['obj'];print(f'      primal value {ub:.3e}',file=log,flush=True)
            if ub<1e-5: return True,R0,best
        if time.time()-T0>budget: break
    return (False if best[1]>0 else None),R,best
if __name__=='__main__':
    # classes.py spec b0 budget out [inpool]
    sp_,b0,bud,out=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4];D,T=build(SPECS[sp_]);rng=np.random.default_rng(int(b0*1e6))
    print('models',D['m'],'types',[(t.name,t.r,t.dim,t.nm) for t in T],flush=True)
    for t in T: print('  ',t.name,'classes',t.labels,'inner',t.inner,'constraints',[(list(map(int,a)),round(float(b),3)) for a,b in zip(t.G,t.g)],flush=True)
    if len(sys.argv)>5:
        for t,(X,b) in zip(T,pickle.load(open(sys.argv[5],'rb'))['pts']): t.pts,t.b=X,b
    r,R,best=decideq(D,T,b0,rng,bud,save=out,cap=int(os.environ.get('CAP','900')),per=int(os.environ.get('PER','120')),stop=os.environ.get('GO')!='1')
    pickle.dump(dict(b0=b0,res=r,pts=[(t.pts,t.b) for t in T],y=R['y'],best=best),open(out+'.end','wb'));print(f'CLS {sp_} b0={b0:.5f} feasible={r} f={best[1]:.3e}',flush=True)
