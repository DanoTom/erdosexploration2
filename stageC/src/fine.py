# Coarse root types whose classes are REFINED BY DEGREE.  For classes c,d write d_d(v) = weight of the neighbours of v in class d.
# All degrees are <= 0.4, so for a=min(.4, sum of m_d over the refinements of c) the numbers d_d(v)/a are >=0 and sum to <=1 : they split every
# vertex of c into fractional labels (c,d1),(c,d2),..,(c,0).  A half constant on LABELS is a legitimate fractional half, and its cost only
# involves paths with at most 4 non-root vertices:  int_c d_d', int_c d_d d_d',  int int A 1_c d_d 1_c' d_d'.
# Point z = (m_c ; ordered densities c-c' ; paths c'-c-d ; paths d-c-c'-d').  mu = (m, densities that are label masses); at fixed mu everything is an LP.
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from classes import stat,qpmin,highs_lp,loadf,build,SPECS,masterq,classmasses,CType; import classes
import numpy as np,scipy.sparse as sp,time,pickle,subprocess,hashlib; from itertools import permutations; from math import factorial; from numba import njit
from multiprocessing import Pool
import finecore as fc
PM=os.environ.get('PMOM','./pmom');MIND=os.environ.get('MIND')=='1'
@njit(cache=True)
def monos(Z,fac):
    out=np.ones((len(Z),len(fac)))
    for i in range(len(Z)):
        for j in range(len(fac)):
            v=1.0
            for q in fac[j]:
                if q<0: break
                v*=Z[i,q]
            out[i,j]=v
    return out
@njit(cache=True)
def pvg(z,fac,w):
    """value and gradient of sum w_j z^mono_j"""
    v=0.0;g=np.zeros(len(z));L=fac.shape[1]
    for j in range(len(fac)):
        if w[j]==0: continue
        n=0
        while n<L and fac[j,n]>=0: n+=1
        p=w[j]
        for a in range(n): p*=z[fac[j,a]]
        v+=p
        for a in range(n):
            q=w[j]
            for b in range(n):
                if b!=a: q*=z[fac[j,b]]
            g[fac[j,a]]+=q
    return v,g
class FType:
    def __init__(s,ft,cls,refs,N,d,mass,name,al=.4):
        """ft: fine Type of loadf (for patterns); refs: list of pairs of class LABELS (c,d)"""
        q=CType(ft,cls,name=name);s.base=q;s.name=name;s.mass=mass;s.r=r=q.r;s.k=ft.k;s.adj=list(ft.adj);L=q.labels;s.labels=L;s.al=al;s.G,s.g=q.G,q.g;s.refs=[(L.index(a),L.index(b)) for a,b in refs]
        ok=np.zeros((r,r),bool)
        for a,b in q.pairs: ok[a,b]=ok[b,a]=True
        assert all(ok[a,b] for a,b in s.refs);s.ok=ok;can=lambda p:min(tuple(p),tuple(p)[::-1]);V={}
        add=lambda p:V.setdefault(can(p),len(V))
        for c in range(r): add((c,))
        for c in range(r):
            for e in range(c,r):
                if ok[c,e]: add((c,e))
        for c,e in s.refs:
            for x in range(r):
                if ok[c,x]: add((x,c,e))
        for c,e in s.refs:
            for c2,e2 in s.refs:
                if ok[c,c2]: add((e,c,c2,e2))
        s.V=V;s.dim=len(V);s.vars=list(V);F=[(c,-1) for c in range(r)]+s.refs;nf=len(F);s.nf=nf;s.F=F;gi=lambda p:V.get(can(p),-1)
        s.IR=-np.ones((nf,nf),int);s.IM=np.array([V[(c,)] if e<0 else gi((c,e)) for c,e in F])
        for i,(c,e) in enumerate(F):
            for j,(c2,e2) in enumerate(F):
                if ok[c,c2]: s.IR[i,j]=gi(((e,) if e>=0 else ())+(c,c2)+((e2,) if e2>=0 else ()))
        assert all(s.IR[i,j]>=0 for i,(c,_) in enumerate(F) for j,(c2,_) in enumerate(F) if ok[c,c2])
        s.TR=np.zeros((nf,nf,s.dim))
        for i in range(nf):
            for j in range(nf):
                if s.IR[i,j]>=0: s.TR[i,j,s.IR[i,j]]=1
        s.TM=np.zeros((nf,s.dim));s.TM[np.arange(nf),s.IM]=1
        s.mu=np.array(sorted(set(s.IM)));s.ev=np.array([i for i in range(s.dim) if i not in set(s.mu)]);s.rc={c:[e for a,e in s.refs if a==c] for c in range(r)};s.cau=[(gi((c,e)),V[(c,)],gi((e,c,e))) for c,e in s.refs]
        s.dis=[(gi((c2,c,e)),gi((c,c2,e)),V[(e,)],gi((c,c2)),gi((e,c,c2,e))) for i,(c,e) in enumerate(s.refs) for c2,e2 in s.refs[i:] if e2==e and ok[c,c2]]
        s.Lc=np.array([c for c,e in F]);s.lab=[(c,e) if e>=0 else (c,'*') for c,e in F]
        # moments
        vt=[(-1 if any((p>>i&1) and (p>>j&1) and (ft.adj[i]>>j&1) for i in range(s.k) for j in range(i)) else L.index(cls(p))) for p in range(1<<s.k)]
        inp=f"{s.k} {' '.join(map(str,s.adj))}\n{' '.join(map(str,vt))}\n{s.dim}\n"+'\n'.join(f"{len(p)} {' '.join(map(str,p))}" for p in s.vars)+'\n';h=hashlib.md5((f'{N} '+inp).encode()).hexdigest()[:12];os.makedirs('pmcache',exist_ok=True);fn=f'pmcache/{h}.txt'
        if not os.path.exists(fn): open(fn+'.t','w').write(subprocess.run([PM,str(N),f'{d}/models.txt'],input=inp,capture_output=True,text=True,check=True).stdout);os.rename(fn+'.t',fn)
        T=open(fn).read().split('\n');nm,nt=map(int,T[0].split());mon=[tuple(map(int,x.split()[1:])) for x in T[1:1+nm]];mid=[int(x.split()[0]) for x in T[1:1+nm]];tr=np.array([list(map(int,x.split())) for x in T[1+nm:1+nm+nt]]);m=sum(1 for _ in open(f'{d}/models.txt'))
        D=sp.csr_matrix((tr[:,2]/factorial(N),(tr[:,0],tr[:,1])),shape=(nm,m))[mid]
        # orbits under the automorphisms of the root graph
        auts=[a for a in permutations(range(s.k)) if all(((s.adj[i]>>j)&1)==((s.adj[a[i]]>>a[j])&1) for i in range(s.k) for j in range(s.k))];acts=set()
        for a in auts:
            g=[None]*r
            for p in range(1<<s.k):
                if vt[p]>=0: g[vt[p]]=vt[sum(1<<a[i] for i in range(s.k) if p>>i&1)]
            acts.add(tuple(g))
        for g in acts: assert {(g[a],g[b]) for a,b in s.refs}==set(s.refs),'refinement not invariant'
        s.acts=[np.array([V[can([g[c] for c in p])] for p in s.vars]) for g in acts]     # variable permutations
        key=lambda mo:min(tuple(sorted(int(g[v]) for v in mo)) for g in s.acts);oid={};ids=[oid.setdefault(key(mo),len(oid)) for mo in mon];s.ids=np.array(ids);s.nm=len(oid)
        S=sp.csr_matrix((np.ones(nm),(ids,np.arange(nm))),shape=(s.nm,nm));s.D=(S@D).tocsr();s.S=S;W=max(map(len,mon));s.fac=np.array([list(mo)+[-1]*(W-len(mo)) for mo in mon]);s.cf=1.0;s.pts=np.zeros((0,s.dim));s.b=np.zeros(0);s.Ph=None
        P=[list(p)+[0]*(4-len(p)) for p in s.vars];Fd=np.array([e for c,e in F]);i2=lambda L,k:np.array(L,dtype=np.int64).reshape(-1,k)
        s.T=(r,nf,s.dim,s.IR.astype(np.int64),s.IM.astype(np.int64),s.Lc.astype(np.int64),Fd.astype(np.int64),s.ev.astype(np.int64),np.array(s.G,float).reshape(-1,r),np.array(s.g,float),i2(s.cau,3),i2(s.dis,5),np.array([len(p) for p in s.vars]),i2(P,4),float(al),MIND)
        s.fac=s.fac.astype(np.int64);rng=np.random.default_rng(5);s.MV=np.array([v for v in (highs_lp(rng.normal(size=r),s.G,s.g,np.ones(r),np.zeros(r),np.ones(r),1.0) for _ in range(60*r)) if v is not None]);s.MV=np.maximum(np.unique(np.round(s.MV,12),axis=0),0)
    def rmu(s,rng,cnt):
        Z=np.zeros((cnt,s.dim))
        for z in Z:
            q=s.MV[rng.integers(len(s.MV),size=rng.integers(1,s.r+2))];m=rng.dirichlet(np.ones(len(q))*rng.choice([.5,2]))@q;z[:s.r]=m
            for p,i in s.V.items():
                if len(p)==2: z[i]=m[p[0]]*m[p[1]]*(.5 if p[0]==p[1] else 1)*(rng.random()**rng.choice([.3,1,2]) if i in s.mu else .5)
            for c,ds in s.rc.items():
                ix=[s.IM[s.F.index((c,d))] for d in ds];t=z[ix].sum() if ix else 0
                if t>.4*m[c]: z[ix]*=.4*m[c]/t*rng.random()**.3
        return Z
    def fresh(s,b0,rng,cnt,rlo,rhi,w=None,its=0,rad=.05):
        """cnt random mu's; points of K (random linear objective), polished with P if w is given"""
        Z=s.rmu(rng,cnt);G=rng.normal(size=Z.shape)/np.array([max(.3**(len(p)-1),1e-3) for p in s.vars]);Y,V=fc.many(Z,G,s.fac,np.zeros(len(s.fac)) if w is None else w,s.T,b0,rlo,rhi,its if w is not None else 0,rad);ok=~np.isnan(V);s.hit=ok.mean();return Y[ok],V[ok]
    def improve(s,Z,w,b0,rng,rlo,rhi,its=12,rad=.05):
        g=np.zeros(s.dim);G=[]
        for z in Z: fc.pvg(z,s.fac,w,g);G.append(g.copy())
        Y,V=fc.many(np.ascontiguousarray(Z),np.array(G),s.fac,w,s.T,b0,rlo,rhi,its,rad);ok=~np.isnan(V);return Y[ok],V[ok]
    def extend(s,X,b):
        """points (m,e) of the unrefined CType b -> starting guesses z (paths filled in as if degrees were constant on classes)"""
        Z=np.zeros((len(X),s.dim));Z[:,:s.r]=X[:,:s.r];v=lambda a,c:Z[:,s.V[min((a,c),(c,a))]];m=np.maximum(Z[:,:s.r],1e-9)
        for j,(a,c) in enumerate(b.pairs): Z[:,s.V[(a,c)]]=X[:,s.r+j]
        for p,i in s.V.items():
            if len(p)==3: Z[:,i]=v(p[0],p[1])*v(p[1],p[2])/m[:,p[1]]
            if len(p)==4: Z[:,i]=v(p[0],p[1])*v(p[1],p[2])*v(p[2],p[3])/m[:,p[1]]/m[:,p[2]]
        return Z
    def phi(s,Z): return (s.S@monos(np.ascontiguousarray(Z),s.fac).T).T
    def maps(s,z):
        """label masses M, label densities E and their jacobians"""
        n=s.nf;S=np.eye(n);dS=[]
        for c,ds in s.rc.items():
            if not ds: continue
            tot=sum(z[d] for d in ds);a=max(min(s.al,tot),1e-4);js=[i for i in range(s.r,n) if s.F[i][0]==c]
            for j in js: S[j,j]=1/a;S[c,j]=-1/a
            if 1e-4<tot<s.al:
                Q=np.zeros((n,n))
                for j in js: Q[j,j]=-1/a**2;Q[c,j]=1/a**2
                dS.append((Q,ds))
        R=s.TR@z;Mr=z[s.IM];SR=S@R;E=SR@S.T;M=S@Mr;JM=S@s.TM;JE=np.einsum('ia,abz,jb->ijz',S,s.TR,S,optimize=True)
        for Q,ds in dS:
            X=Q@SR.T;X=X+X.T;v=Q@Mr
            for d in ds: JE[:,:,d]+=X;JM[:,d]+=v
        return M,E,JM,JE
    def cons(s,z,rlo,rhi,b0,mp=None):
        """rows A, b with A dz <= b : all the constraints except the halves, linearised at z (exact in the e-level variables)"""
        M,E,JM,JE=mp or s.maps(z);n=s.nf;A=[];b=[];al=s.al
        for i in range(n):
            A.append(-JM[i]);b.append(M[i]);A.append(JE[i].sum(0)-al*JM[i]);b.append(al*M[i]-E[i].sum())
            if MIND: A.append(4*b0*JM[i]-JE[i].sum(0));b.append(E[i].sum()-4*b0*M[i])
            for j in range(i,n):
                if not JE[i,j].any(): continue
                A.append(-JE[i,j]);b.append(E[i,j]);k=.5 if i==j else 1.;A.append(JE[i,j]-k*(M[i]*JM[j]+M[j]*JM[i]));b.append(k*M[i]*M[j]-E[i,j])
        ro=np.zeros(s.dim)
        for c in range(s.r):
            for d in range(s.r):
                if s.IR[c,d]>=0: ro[s.IR[c,d]]+=1
        A+=[ro,-ro];b+=[rhi-ro@z,ro@z-rlo]
        for g,h in zip(s.G,s.g): q=np.zeros(s.dim);q[:s.r]=g;A.append(q);b.append(h-g@z[:s.r])
        for e,m,q in s.cau:
            if z[m]>1e-9: v=np.zeros(s.dim);v[e]=2*z[e]/z[m];v[m]=-(z[e]/z[m])**2;v[q]-=1;A.append(v);b.append(z[q]-z[e]**2/z[m])
        for p,q,m,e,f in s.dis:
            v=np.zeros(s.dim);v[p]+=1;v[q]+=1;v[m]-=z[e];v[e]-=z[m];A.append(v);b.append(z[m]*z[e]-z[p]-z[q])
            v=np.zeros(s.dim);v[f]+=1;v[p]-=z[m]/4;v[q]-=z[m]/4;v[m]-=(z[p]+z[q])/4;A.append(v);b.append(z[m]*(z[p]+z[q])/4-z[f])
        return np.array(A),np.array(b)
    def cut(s,S,mp,z,b0):
        """rows of the halves S (from stat) linearised at z"""
        M,E,JM,JE=mp;A=[];b=[]
        for row in S: v,x,la=row[0],row[1:s.nf+1],row[s.nf+1];A.append(-(.5*np.einsum('i,ijz,j->z',x,JE,x)-la*(x@JM)));b.append(v-b0)
        return A,b
    def emin(s,z0,c,b0,rlo,rhi,box=None,cuts=30):
        """min c.z over the slice of K at the mu of z0 (box: half-width of a trust region around z0 in the e-level variables). None = empty"""
        ev=s.ev;z=z0.copy();mp=s.maps(z);A,b=s.cons(z,rlo,rhi,b0,mp)
        if (b[~np.abs(A[:,ev]).any(1)]<-1e-10).any(): return None
        A=[a[ev] for a in A];b=list(b+0.0);lo=-z[ev];hi=np.full(len(ev),1.)
        if box is not None: lo=np.maximum(lo,-box);hi=np.minimum(hi,box)
        ze=np.zeros(len(ev));M=mp[0]
        for _ in range(cuts):
            x=highs_lp(c[ev],np.array(A),np.array(b),np.zeros(len(ev)),lo,hi)
            if x is None: return None
            y=z.copy();y[ev]+=x;R=s.TR@y;E=mp[1]+np.einsum('ijz,z->ij',mp[3][:,:,ev],x);S=stat(M,E,s.nf,.5,b0-1e-10)
            if not len(S): return np.maximum(y,0)
            for row in S[np.argsort(S[:,0])[:8]]:
                t=row[1:s.nf+1];q=.5*np.einsum('i,ijz,j->z',t,mp[3][:,:,ev],t);A.append(-q);b.append(row[0]-q@x-b0*(1+1e-9)-1e-12)
        return None
    def fw(s,z,w,b0,rlo,rhi,its=6):
        """descend in the e-level variables: linearise P, solve the LP, line search (the slice is convex)"""
        v,g=pvg(z,s.fac,w)
        for _ in range(its):
            y=s.emin(z,g,b0,rlo,rhi)
            if y is None or g[s.ev]@(y-z)[s.ev]>-1e-10: break
            best=(v,None)
            for t in (1,.6,.3,.1):
                x=z+t*(y-z);u=pvg(x,s.fac,w)[0]
                if u<best[0]-1e-12: best=(u,x)
            if best[1] is None: break
            z=best[1];v,g=pvg(z,s.fac,w)
        return z,v
    def randmu(s,rng):
        m=classes.mrand(s,rng);z=np.zeros(s.dim)
        if m is None: return None
        m=np.maximum(m,0);z[:s.r]=m
        for p,i in s.V.items():
            if len(p)==2: z[i]=m[p[0]]*m[p[1]]*(.5 if p[0]==p[1] else 1)*(rng.random()**rng.choice([.3,1,2]) if i in s.mu else .5)
        for c,ds in s.rc.items():                       # total degree of a class <= .4
            t=sum(z[s.IM[s.F.index((c,d))]] for d in ds)
            if t>.4*m[c]:
                for d in ds: z[s.IM[s.F.index((c,d))]]*=.4*m[c]/t*rng.random()**.3
        return z
    def seed(s,b0,rng,cnt,rlo,rhi,w=None,tmax=30):
        X=[];T0=time.time();tr=0
        while len(X)<cnt and time.time()-T0<tmax:
            z=s.randmu(rng)
            if z is None: return np.zeros((0,s.dim))
            tr+=1;y=s.emin(z,rng.normal(size=s.dim)/np.maximum(z.max(),1e-2) if w is None or rng.random()<.3 else pvg(z,s.fac,w)[1],b0,rlo,rhi)
            if y is None: continue
            if w is not None: y=s.fw(y,w,b0,rlo,rhi,3)[0]
            X.append(y)
        s.hit=len(X)/max(tr,1);return np.array(X).reshape(-1,s.dim)
    def polish(s,z,w,b0,rlo,rhi,its=25,rad=.05):
        z,v=s.fw(z,w,b0,rlo,rhi,3)
        for _ in range(its):
            mp=s.maps(z);A,b=s.cons(z,rlo,rhi,b0,mp);S=stat(mp[0],mp[1],s.nf,.5,b0+max(.4*rad,1e-4));S=S[np.argsort(S[:,0])[:60]];A2,b2=s.cut(S,mp,z,b0);A=np.vstack([A]+A2) if A2 else A;b=np.r_[b,b2]
            _,g=pvg(z,s.fac,w);sc=np.array([rad if len(p)==1 else rad*max(np.prod([z[c] for c in p]),.02**(len(p)-1)) for p in s.vars]);aeq=np.zeros(s.dim);aeq[:s.r]=1
            d=highs_lp(g,A,np.maximum(b,0),aeq,np.maximum(-sc,-z),sc)
            if d is None: break
            ok=False;t=1.
            for k in range(4):
                y=np.maximum(z+t*d,0);y[:s.r]/=y[:s.r].sum();x=s.emin(y,pvg(y,s.fac,w)[1],b0,rlo,rhi,box=3*sc[s.ev]+1e-9)
                if x is not None:
                    u=pvg(x,s.fac,w)[0]
                    if u<v-1e-12: ok=True;break
                t/=3
            if not ok:
                rad/=4
                if rad<1e-6: break
                continue
            dv=v-u;z,v=x,u
            if k==0: rad=min(rad*1.5,.2)
            if dv<1e-8*max(1,abs(v)) and rad<1e-3: break
        return z,v
    def beta(s,z): M,E,_,_=s.maps(z);return qpmin(M,E,s.nf,.5,-1.)
    def inK(s,z,b0,rlo,rhi,tol=1e-8): return bool((s.cons(z,rlo,rhi,b0)[1]>=-tol).all() and s.beta(z)>=b0-tol)
