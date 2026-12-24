import sys;sys.path.insert(0,''+__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'')
from atoms import *; from ceiling import named
import networkx as nx, warnings; warnings.filterwarnings('ignore')
from math import factorial
def comps(n,k):
    if k==1: yield (n,); return
    for i in range(n+1):
        for r in comps(n-i,k-1): yield (i,)+r
class Exact:
    def __init__(s,N,d):
        s.N=N; mods=[tuple(map(int,l.split()[1:])) for l in open(f'{d}/models.txt')]; s.h={}
        s.G=[]
        for i,a in enumerate(mods):
            g=nx.Graph(); g.add_nodes_from(range(N)); g.add_edges_from((i,j) for i in range(N) for j in range(i) if a[i]>>j&1); s.G.append(g); s.h.setdefault(nx.weisfeiler_lehman_graph_hash(g,iterations=3),[]).append(i)
        s.cache={}
    def ident(s,V,A):
        key=tuple(int(A[a,b]) for i,a in enumerate(V) for b in V[:i])
        if key not in s.cache:
            g=nx.Graph(); g.add_nodes_from(range(s.N)); g.add_edges_from((i,j) for i in range(s.N) for j in range(i) if A[V[i],V[j]])
            c=s.h[nx.weisfeiler_lehman_graph_hash(g,iterations=3)]; s.cache[key]=c[0] if len(c)==1 else [i for i in c if nx.is_isomorphic(s.G[i],g)][0]
        return s.cache[key]
    def y(s,A,w):
        n=len(A);y=np.zeros(len(s.G))
        for c in comps(s.N,n):
            p=float(factorial(s.N))
            for ci,wi in zip(c,w): p*=wi**ci/factorial(ci)
            if p: y[s.ident([i for i in range(n) for _ in range(c[i])],A)]+=p
        return y
def mineig(D,y):
    r=0
    for k,n,t in D['psd']:
        M=np.zeros((n,n)); np.add.at(M,(t[:,0],t[:,1]),t[:,3]*y[t[:,2]]); M=M+np.triu(M,1).T; r=min(r,np.linalg.eigvalsh(M)[0]/abs(t[:,3]).max())
    return r
if __name__=='__main__':
    G=named()
    for N,d in ((6,'x6'),(7,'x7')):
        D,T=load(N,d,[1,2,3,4]); X=Exact(N,d)
        for g in ('C5','Petersen','G3(Mobius8)'):
            if N==7 and g=='Petersen': w=np.ones(10)/10
            A=G[g]; w=np.random.default_rng(2).dirichlet(np.ones(len(A))*3); y=X.y(A,w); y5=mineig(D,y)
            # moment check: type moments must equal the exact mixture over root placements
            err=0
            for t in T:
                if t.k>2: continue
                tot=np.zeros(t.nm)
                import itertools
                for R in itertools.product(range(len(A)),repeat=t.k):
                    if any(((t.adj[i]>>j)&1)!=A[R[i],R[j]] for i in range(t.k) for j in range(i)): continue
                    pt=np.zeros(t.dim); lab=[sum(int(A[v,R[i]])<<i for i in range(t.k)) for v in range(len(A))]; pos={q:i for i,q in enumerate(t.pats)}
                    E=np.zeros((t.n,t.n))
                    for u in range(len(A)):
                        pt[pos[lab[u]]]+=w[u]
                        for v in range(len(A)):
                            if A[u,v]: E[pos[lab[u]],pos[lab[v]]]+=w[u]*w[v]
                    for j,(p,q) in enumerate(t.pairs): pt[t.n+j]=E[p,q]
                    tot+=np.prod([w[r] for r in R])*t.phi(pt[None])[0]
                err=max(err,np.abs(t.D@y-tot).max())
            print(N,g,'sum y',round(y.sum(),12),'min eig',f'{y5:.1e}','moment error',f'{err:.1e}',flush=True)
