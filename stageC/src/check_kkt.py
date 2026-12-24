# Validation of the KKT version: find a local maximiser w of beta(F,.) by successive LPs, read mu from the LP duals,
# build the exact (y,y') of that weighted graph and check every constraint and every atom.   usage: check_kkt.py N graph seed
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from atomsk import *; from ceiling import named; from scipy.optimize import linprog
def strategies(A,w,slack):
    """all (T,p): red T, partial p, as (cost,mask,p); cost within slack of the best"""
    n=len(w);S=1<<n;mt=np.zeros(S);ct=np.zeros(S);d=np.zeros((S,n))
    for v in range(n): b=1<<v; mt[b:2*b]=mt[:b]+w[v]; ct[b:2*b]=ct[:b]+w[v]*d[:b,v]; d[b:2*b]=d[:b]+A[v]*w[v]
    out=[]
    for p in range(n):
        r=.5-mt;ok=(r>=-1e-12)&(r<=w[p]+1e-12)&((np.arange(S)>>p&1)==0);i=np.where(ok)[0];out.append(np.c_[ct[i]+r[i]*d[i,p],i,np.full(len(i),p)])
    Q=np.vstack(out);b=Q[:,0].min();return b,Q[Q[:,0]<=b+slack],d
def grads(A,w,Q,d,tol=None):
    """gradient of each strategy (theta/2 + x_v (D_v-theta), D_v counts the partial vertex too); tol: keep only valid thresholds"""
    n=len(w);G=[];TH=[];K=[]
    for j,(c,T,p) in enumerate(Q):
        T=int(T);p=int(p);th=d[T,p];red=(T>>np.arange(n)&1)==1;fp=max(0.,.5-w[red].sum());D=d[T]+fp*A[p];blue=~red
        if fp>w[p]-1e-10: blue[p]=False
        if tol is not None and ((D[red]>th+tol).any() or (D[blue]<th-tol).any()): continue
        x=np.full(n,th/2);x[red]+=D[red]-th;G.append(x);TH.append(th);K.append(j)
    return np.array(G),TH,Q[K]
def ascent(A,w,rng,its=400):
    n=len(w);r=.05
    for _ in range(its):
        b,Q,d=strategies(A,w,.25*r+1e-9);G=grads(A,w,Q,d)[0]
        R=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[-G,np.ones(len(Q))],b_ub=Q[:,0],A_eq=[np.r_[np.ones(n),0]],b_eq=[0],bounds=[(max(-r,-x),r) for x in w]+[(None,None)],method='highs')
        if R.x is None: r/=2; continue
        w2=np.maximum(w+R.x[:n],0);w2/=w2.sum();b2=strategies(A,w2,0)[0]
        if b2>b+1e-13: w=w2
        else: r/=2
        if r<1e-10: break
    return w
def dens(N,V,W,B,col,mods,ncan):
    q=len(V);y=np.zeros(len(mods));memo={}
    def comps(n,k):
        if k==1: yield (n,);return
        for i in range(n+1):
            for r in comps(n-i,k-1): yield (i,)+r
    for c in comps(N,q):
        p=float(factorial(N))
        for ci,wi in zip(c,W): p*=wi**ci/factorial(ci)
        ix=[i for i in range(q) for _ in range(c[i])];cc=tuple(col[i] for i in ix);a=tuple(tuple(B[i][j] for j in ix) for i in ix);k=(cc,a)
        if k not in memo: memo[k]=mods[ncan(cc,a,N)]
        y[memo[k]]+=p
    return y
if __name__=='__main__':
    from run6c import canon
    N,g,seed=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]);rng=np.random.default_rng(seed);A=named()[g].astype(float);n=len(A)
    w=ascent(A,rng.dirichlet(np.ones(n)*4),rng);w[w<1e-7]=0;w/=w.sum();sup=np.where(w>0)[0];A=A[np.ix_(sup,sup)];w=w[sup];n=len(w);b,Q,d=strategies(A,w,1e-8)
    G,TH,Q=grads(A,w,Q,d,1e-7);J=len(G);R=linprog(np.r_[np.zeros(J),np.ones(n)],A_ub=np.vstack([np.c_[G.T,-np.eye(n)],np.c_[-G.T,-np.eye(n)]]),b_ub=np.r_[np.full(n,2*b),np.full(n,-2*b)],A_eq=[np.r_[np.ones(J),np.zeros(n)]],b_eq=[1],method='highs-ds')
    mu=R.x[:J];print(f'{g} support {n} beta {b:.9f} weights {np.round(np.sort(w),4)} strategies {J} used {(mu>1e-9).sum()} KKT residual {R.fun:.1e} thetas {sorted(set(np.round(np.array(TH)[mu>1e-9],4)))}',flush=True)
    dirs={k:f's{k}' for k in range(N-2,N+1)};K,Ty=loadk(N,dirs,{1:N,2:N});setb0(K,b);mods=[{canon(c,a,k):i for i,(c,a) in enumerate(readm(dirs[k],k))} for k in (N,)][0]
    y=np.zeros(K['m']);y1=np.zeros(K['mm']);rhs=[np.zeros(t.nm) for t in Ty];mn=1;lohi=1;nf=0
    for j in np.where(mu>1e-9)[0]:
        T=int(Q[j,1]);p=int(Q[j,2]);f=np.where(T>>np.arange(n)&1,w,0.);f[p]=max(0,.5-f.sum());V=[(v,1,f[v]) for v in range(n) if f[v]>1e-12]+[(v,0,w[v]-f[v]) for v in range(n) if w[v]-f[v]>1e-12]
        q=len(V);W=np.array([x[2] for x in V]);col=[x[1] for x in V];B=[[int(A[x[0],z[0]]) for z in V] for x in V];yS=dens(N,V,W,B,col,mods,canon);tau=(TH[j]-K['tlo'])/(K['thi']-K['tlo']);y+=mu[j]*yS;y1+=mu[j]*tau*(K['W']@yS)
        for ti,t in enumerate(Ty):
            pos={x:i for i,x in enumerate(t.pats)}
            for Rt in itertools.product(range(q),repeat=t.k):
                if any(col[Rt[i]]!=t.col[i] for i in range(t.k)) or any(((t.adj[i]>>jj)&1)!=B[Rt[i]][Rt[jj]] for i in range(t.k) for jj in range(i)): continue
                lab=[pos[(col[v]<<t.k)|sum(B[v][Rt[i]]<<i for i in range(t.k))] for v in range(q)];x=np.zeros(t.dim);E=np.zeros((t.n,t.n))
                for u in range(q):
                    x[lab[u]]+=W[u]
                    for v in range(q): E[lab[u],lab[v]]+=W[u]*W[v]*B[u][v]
                for jj,(a,c) in enumerate(t.pairs): x[t.n+jj]=E[a,c]
                x[-1]=tau;lo,hi=trange(x,t.n,t.pp,t.red,t.root,t.rc,K['tlo'],K['thi']);lohi=min(lohi,TH[j]-lo,hi-TH[j]);mn=min(mn,halfmin(x[:t.n],toE(x,t.n,t.pp),t.n,t.z0,t.z1,.5,-1.)-b);nf+=not feasc(x,t.n,t.pp,t.F,1.0);rhs[ti]+=mu[j]*np.prod([W[r] for r in Rt])*t.phi(x[None])[0]
    Y=np.r_[y,y1];eig=min(np.linalg.eigvalsh(np.tensordot(Y[h],X,1))[0] for _,h,X,_ in K['BL'].b);err=max(np.abs(t.D@Y-r).max() for t,r in zip(Ty,rhs))
    ek=np.abs(K['E']@Y);print(f'   sum {y.sum():.9f} eq {ek[:-K["neqk"]].max():.1e} KKT rows {ek[-K["neqk"]:].max():.1e} ineq {(K["C"]@Y).min():.1e} eig {eig:.1e} moments {err:.1e} halves-beta {mn:.1e} theta range {lohi:.1e} infeasible {nf}',flush=True)
