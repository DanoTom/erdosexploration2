# Real weighted graphs with a truly optimal half S must satisfy every constraint of the coloured relaxation.
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from atomsc import *; from ceiling import named; import itertools
def best_half(A,w):
    n=len(A);best=(9,)
    for r in range(n):
        for T in itertools.combinations(range(n),r):
            s=sum(w[i] for i in T)
            if s>.5+1e-12: continue
            for p in range(n):
                if p in T or s+w[p]<.5-1e-12: continue
                f=np.zeros(n);f[list(T)]=w[list(T)];f[p]=.5-s;c=f@A@f/2
                if c<best[0]-1e-13: best=(c,f)
    return best
def comps(n,k):
    if k==1: yield (n,);return
    for i in range(n+1):
        for r in comps(n-i,k-1): yield (i,)+r
def canon(c,adj,n,inv={}):
    b=None
    for p in itertools.permutations(range(n)):
        cc=tuple(c[i] for i in p)
        if b is not None and cc>b[0]: continue
        k=(cc,tuple(adj[p[i]][p[j]] for i in range(n) for j in range(i)))
        if b is None or k<b: b=k
    return b
N,d=int(sys.argv[1]),sys.argv[2]; D,T=loadc(N,d,[1,2]); mods={}
for i,l in enumerate(open(f'{d}/models.txt')):
    q=l.split();a=list(map(int,q[3:]));mods[canon([int(x) for x in q[2]],[[a[i]>>j&1 for j in range(N)] for i in range(N)],N)]=i
rng=np.random.default_rng(int(sys.argv[3]));MODE=sys.argv[5];NEG=MODE=='neg';CONC=float(sys.argv[6]) if len(sys.argv)>6 else 60.
for g in sys.argv[4].split(','):
    A=named()[g].astype(float);n=len(A);w=np.ones(n)/n if MODE in ("u","neg") else rng.dirichlet(np.ones(n)*CONC);b,f=best_half(A,w)
    if NEG:  # control: a half that is not optimal must be caught (loc < 0 or best half < cost(S))
        f=w/2;b=f@A@f/2
    V=[(v,1,f[v]) for v in range(n) if f[v]>1e-12]+[(v,0,w[v]-f[v]) for v in range(n) if w[v]-f[v]>1e-12]; q=len(V);W=np.array([x[2] for x in V]);col=[x[1] for x in V];B=np.array([[int(A[x[0],z[0]]) for z in V] for x in V])
    y=np.zeros(D['m']);memo={}
    for c in comps(N,q):
        p=float(factorial(N))
        for ci,wi in zip(c,W): p*=wi**ci/factorial(ci)
        idx=[i for i in range(q) for _ in range(c[i])]; key=(tuple(col[i] for i in idx),tuple(B[i,j] for a,i in enumerate(idx) for j in idx[:a]))
        if key not in memo: memo[key]=mods[canon([col[i] for i in idx],[[B[i,j] for j in idx] for i in idx],N)]
        y[memo[key]]+=p
    mn=0
    for k,nn,t in D['psd']:
        M=np.zeros((nn,nn));np.add.at(M,(t[:,0],t[:,1]),t[:,3]*y[t[:,2]]);M=M+np.triu(M,1).T;mn=min(mn,np.linalg.eigvalsh(M)[0]/np.abs(t[:,3]).max())
    err=0;worst=1;bad=0
    for t in T:
        tot=np.zeros(t.nm);pos={x:i for i,x in enumerate(t.pats)}
        for R in itertools.product(range(q),repeat=t.k):
            if any(col[R[i]]!=t.col[i] for i in range(t.k)) or any(((t.adj[i]>>j)&1)!=B[R[i],R[j]] for i in range(t.k) for j in range(i)): continue
            lab=[pos[(col[v]<<t.k)|sum(int(B[v,R[i]])<<i for i in range(t.k))] for v in range(q)];x=np.zeros(t.dim);E=np.zeros((t.n,t.n))
            for u in range(q):
                x[lab[u]]+=W[u]
                for v in range(q): E[lab[u],lab[v]]+=W[u]*W[v]*B[u,v]
            for j,(a,c) in enumerate(t.pairs): x[t.n+j]=E[a,c]
            tot+=np.prod([W[r] for r in R])*t.phi(x[None])[0]; h=halfmin(x[:t.n],toE(x,t.n,t.pp),t.n,t.z0,t.z1,.5,-1.);worst=min(worst,h-b); bad+=not feasc(x,t.n,t.pp,t.F,1.0)
        err=max(err,np.abs(t.D@y-tot).max())
    print(f'N={N} {g} beta={b:.6f} sum {y.sum():.10f} eig {mn:.1e} eq {np.abs(D["eq"]@y).max():.1e} loc {(D["loc"]@y).min():.1e} costS {D["rr"]@y/comb(N,2)/2-b:.1e} moments {err:.1e} best half - beta {worst:.1e} infeasible points {bad}',flush=True)
