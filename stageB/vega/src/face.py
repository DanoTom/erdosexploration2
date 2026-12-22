"""face.py lift2.txt out < binary Y (k x k doubles) : helper of vegalift (search side, not trusted).
Near a tight point (cost exactly 1/50) the structure is a balanced blow-up of the pentagon: every block is divided among the 5 classes. This finds the
division, computes exactly the linear span of all such points of the same kind, and writes integer forms that vanish on it, close to the negative directions of Y."""
import sys, itertools, random, numpy as np
from scipy.optimize import least_squares
from flint import fmpz_mat, fmpq_mat, fmpq
L=open(sys.argv[1]).read().split('\n'); K,n,m,nf,nq=map(int,L[0].split()); F=[list(map(int,L[1+i].split())) for i in range(n)]; P=[tuple(map(int,L[1+n+i].split())) for i in range(m)]
cadj=lambda a,b:(a-b)%5 in (1,4)
def model(sup,x):                                   # x[(B,c)] -> the 26 numbers (z of a block of mass 0: 0)
    w=[0]*n
    for (b,c),v in x.items(): w[b]=w[b]+v
    out=list(w)
    for p,q in P:
        e=0
        for c in sup.get(p,()):
            for d in sup.get(q,()):
                if cadj(c,d): e=e+x[p,c]*x[q,d]
        out+= [e/w[p] if w[p] else 0, e/w[q] if w[q] else 0]
    return out
def partial(b,d): return (b,d) in P or (d,b) in P
def types(om,eps):
    B=sorted([b for b in range(n) if om[b]>eps],key=lambda b:-om[b]); inner=set(range(8,n)); subs=[[c] for c in range(5)]+[list(t) for t in itertools.combinations(range(5),2)]+[list(t) for t in itertools.combinations(range(5),3)]
    res=[]
    def ok(b,S,d,T):
        if F[b][d]: return all(cadj(c,e) for c in S for e in T)
        if partial(b,d): return True
        return not any(cadj(c,e) for c in S for e in T)
    def go(i,sup):
        if len(res)>400: return
        if i==len(B):
            if set(c for S in sup.values() for c in S)==set(range(5)): res.append(dict(sup))
            return
        b=B[i]
        for S in subs:
            if len(S)>1 and b not in inner: break
            if i==0 and S not in ([0],[0,1],[0,2],[0,1,2],[0,1,3]): continue
            if all(ok(b,S,d,T) for d,T in sup.items()): sup[b]=S; go(i+1,sup); del sup[b]
    go(0,{}); return sorted(res,key=lambda s:sum(len(S) for S in s.values()))
def fit(om,sup):
    ks=[(b,c) for b in sup for c in sup[b]]; dead=[j for i,(p,q) in enumerate(P) for j in (n+2*i,n+2*i+1) if (p if j==n+2*i else q) not in sup]
    use=[j for j in range(K) if j not in dead]
    def r(t):
        x=dict(zip(ks,np.abs(t))); o=model(sup,x); cl=[sum(v for (b,c),v in x.items() if c==d)-1 for d in range(5)]; return np.array([o[j]-om[j] for j in use]+cl)
    s=least_squares(r,[om[b]/len(sup[b]) for b,c in ks],max_nfev=60); return np.abs(s.fun).max(),dict(zip(ks,np.abs(s.x))),dead
def span(sup,dead):
    R=random.Random(1); rows=[]
    for _ in range(45):
        x={(b,c):R.randint(1,97) for b in sup for c in sup[b]}
        for d in range(5):
            t=sum(v for (b,c),v in x.items() if c==d)
            for kc in x:
                if kc[1]==d: x[kc]=fmpq(x[kc],t)
        rows.append([fmpq(v) if not isinstance(v,fmpq) else v for v in model(sup,x)])
    rows+=[[fmpq(int(i==j)) for i in range(K)] for j in dead]
    M,rk=fmpq_mat(rows).rref(); piv=[next(c for c in range(K) if M[i,c]!=0) for i in range(rk)]; N=[]
    for f in range(K):
        if f in piv: continue
        v=[fmpq(0)]*K; v[f]=fmpq(1)
        for i,c in enumerate(piv): v[c]=-M[i,f]
        D=1
        for a in v: D=int(D*a.q/np.gcd(int(D),int(a.q))) if a.q!=1 else D
        N.append([int((a*D).p) for a in v])
    if not N: return N
    N=fmpz_mat(N).lll(); return [[int(N[i,j]) for j in range(K)] for i in range(N.nrows())]
def identify(om):
    best=None
    for eps in (2e-3,2e-2):
        for sup in types(om,eps)[:40]:
            r=fit(om,sup)
            if best is None or r[0]<best[0]*0.3: best=(r[0],r[2],sup)
            if best[0]<3e-3: break
        if best and best[0]<2e-2: return best
    return None
def main():
    Y=np.frombuffer(sys.stdin.buffer.read(),float).reshape(K,K); ev,U=np.linalg.eigh(Y); v=U[:,-1]; info="ev %.2g %.2g"%(ev[-1],ev[-2]); out=[]
    s=v[:n].sum(); om=5*v/s
    for eps in (2e-3,2e-2):
        T=types(om,eps); best=None
        for sup in T[:40]:
            r=fit(om,sup)
            if best is None or r[0]<best[0]*0.3: best=r+(sup,)
            if best[0]<3e-3: break
        if best and best[0]<2e-2: break
    if best and best[0]<2e-2:
        N=np.array(span(best[3],best[2]),dtype=object); Nf=N.astype(float); info+=" type %s res %.1g span %d"%(best[3],best[0],K-len(N))
        nr=np.sqrt((Nf**2).sum(1)); Nn=Nf/nr[:,None]; M=Nn@Y@Nn.T; e,W=np.linalg.eigh(M); info+=" min %.2g"%e[0]
        for i in range(len(e)):
            if e[i]<-1e-13:
                c=W[:,i]/nr; c=c/np.abs(c).max(); l=[int(sum(int(round(64*a))*int(b) for a,b in zip(c,N[:,j]))) for j in range(K)]; g=np.gcd.reduce([abs(a) for a in l]) or 1; out.append([a//int(g) for a in l])
    else: info+=" no type (%d candidates, best %.2g)"%(len(T),best[0] if best else -1)
    open(sys.argv[2],'w').write(info+"\n"+"".join(" ".join(map(str,l))+"\n" for l in out))
if __name__=="__main__": main()
