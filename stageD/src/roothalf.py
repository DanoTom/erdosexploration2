# best half constant on adjacency classes to k roots, for Cayley graphs with uniform weights (each class: fraction in [0,1])
import sys,itertools,numpy as np;from harm import S as SETS,sym
def adj(md,D):
    el=list(itertools.product(*map(range,md)));ix={e:i for i,e in enumerate(el)};A=np.zeros((len(el),)*2,int)
    for e in el:
        for s in D: A[ix[e],ix[tuple((a+b)%m for a,b,m in zip(e,s,md))]]=1
    return A
def half(m,E,h):  # min over T full + one fractional class; m masses, E[c,c'] edge weight (diag = internal edges)
    k=len(m);best=(9,None)
    for T in range(1<<k):
        t=[c for c in range(k) if T>>c&1];mt=m[t].sum()
        if mt>h+1e-12: continue
        et=sum(E[a,b] for i,a in enumerate(t) for b in t[i:]);r=h-mt
        if r<1e-12: best=min(best,(et,(t,)),key=lambda x:x[0]);continue
        for p in range(k):
            if T>>p&1 or m[p]<r-1e-12: continue
            q=r/m[p];v=et+q*sum(E[a,p] for a in t)+q*q*E[p,p]
            if v<best[0]: best=(v,(t,p,q))
    return best
def best(A,roots,extra=None):
    n=len(A);code=sum(A[r]<<i for i,r in enumerate(roots));u,inv=np.unique(code,return_inverse=True);k=len(u);Z=np.eye(k)[inv];M=Z.T@A@Z/n/n;E=M.copy();E[np.diag_indices(k)]/=2;return half(Z.sum(0)/n,E,.5)[0]
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for nm in sys.argv[1:]:
        md,D=SETS[nm];D=sym(md,D);A=adj(md,D);n=len(A);o=[]
        for k in (1,2,3,4):
            C=[(0,)+c for c in itertools.combinations(range(1,n),k-1)]
            if len(C)>1500: C=[C[i] for i in rng.choice(len(C),1500,replace=False)]
            o.append(min(best(A,c) for c in C))
        # true beta: local search on exact halves of the n-vertex graph with one split vertex
        bb=9
        for _ in range(400):
            x=np.zeros(n);p=rng.permutation(n);x[p[:n//2]]=1
            if n%2: x[p[n//2]]=.5
            imp=True
            while imp:
                imp=False;g=A@x;c=x@g/2
                for i in np.argsort(-g*(x>0)):
                    for j in np.argsort(g+99*(x>=1))[:12]:
                        if i!=j and x[i]>x[j]:
                            y=x.copy();y[i],y[j]=x[j],x[i];cy=y@A@y/2
                            if cy<c-1e-9: x=y;imp=True;break
                    if imp: break
            bb=min(bb,x@A@x/2/n/n)
        print(f'{nm:12s} d={len(D)/n:.4f} beta(uniform)<={bb:.5f} | best class half with 1,2,3,4 roots: '+' '.join(f'{v:.5f}' for v in o),flush=True)
