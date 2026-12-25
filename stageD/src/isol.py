# for real D: min over local functions F of  sum_chi |F^|^2 T_K(chi) / sum |F^|^2   (T_K: K = exact, or best majorant with harmonics 1..K), cyclic or product groups
import sys,itertools,numpy as np;from harm import S as SETS,sym,major;from scipy.linalg import eigh
def setup(md,D):
    n=int(np.prod(md));el=np.array(list(itertools.product(*map(range,md))));w=np.ones(len(md),int)
    for i in range(len(md)-2,-1,-1): w[i]=w[i+1]*md[i+1]
    ph=(el/np.array(md))@el.T%1;F=np.exp(-2j*np.pi*ph)/n;inD=np.zeros(n,int);inD[[int(np.dot(d,w)) for d in D]]=1
    lin=lambda *t:(sum(c*x for c,x in t)%np.array(md))@w
    return n,el,ph,F,inD,lin
def run(nm):
    md,D=SETS[nm];D=sym(md,D);n,el,ph,F,inD,lin=setup(md,D);di=np.where(inD)[0];q=ph[:,di];T=(1-2*np.minimum(q,1-q)).sum(1)/n;T[0]=1.
    d=len(D)/n;lamk=lambda k:np.cos(2*np.pi*k*q).sum(1)/n
    T3=np.array([1. if c==0 else (major(d,[lamk(k)[c] for k in(1,2,3)],(1,2,3)) if T[c]<.0999 else T[c]) for c in range(n)])
    X=el[None,:,:]
    def fam(roots,forms,hidden=()):
        # roots: r0 ; pattern of forms(coefs on roots, x, hidden) ; average over hidden
        r0=roots;res={}
        A=list(itertools.product(range(n),repeat=r0)) if n**r0<=2000 else [tuple(np.random.default_rng(1).integers(n,size=r0)) for _ in range(1200)]
        for a in A:
            av=[el[i] for i in a]
            rp=tuple(inD[lin(*[(c[i],av[i]) for i in range(r0)],(0,el[0]))] for c in forms if c[r0]==0 and not any(c[r0+1:]) )
            fs=[c for c in forms if c[r0]!=0 or any(c[r0+1:])]
            if not hidden: code=sum(inD[lin(*[(c[i],av[i]) for i in range(r0)],(c[r0],el))]<<j for j,c in enumerate(fs));fv={}
            H=[()] if not hidden else [(h,) for h in range(n)]
            acc={}
            for h in H:
                hv=[el[i] for i in h];code=np.zeros(n,int)
                for j,c in enumerate(fs): code|=np.broadcast_to(inD[lin(*[(c[i],av[i]) for i in range(r0)],*[(c[r0+1+i],hv[i]) for i in range(len(h))],(c[r0],el))],(n,))<<j
                for u in np.unique(code): acc.setdefault(u,np.zeros(n));acc[u]+=(code==u)/len(H)
            res.setdefault(rp,[]).append(acc)
        out=9;out3=9
        for rp,L in res.items():
            keys=sorted(set().union(*L));M=np.zeros((len(keys),)*2);N=M.copy();N3=M.copy()
            for acc in L:
                V=np.array([F@acc.get(k,np.zeros(n)) for k in keys]);M+=(V@V.conj().T).real;N+=((V*T)@V.conj().T).real;N3+=((V*T3)@V.conj().T).real
            e,U=np.linalg.eigh(M);ok=e>1e-9*e[-1];B=U[:,ok]/np.sqrt(e[ok]);out=min(out,np.linalg.eigvalsh(B.T@N@B)[0]);out3=min(out3,np.linalg.eigvalsh(B.T@N3@B)[0])
        return f'{out:.5f}/{out3:.5f}'
    f1=[(1,0),(0,1),(1,1),(-1,1)];f2=f1+[(2,0),(0,2),(1,2),(-1,2),(2,1),(-2,1)]
    f0=[(1,),(2,),(3,)]
    h1=[(1,0),(0,1),(1,1),(1,-1)];h2=h1+[(2,0),(2,1),(2,-1),(1,2),(1,-2),(0,2)]
    g=[(1,0,0),(0,1,0),(1,1,0),(1,-1,0),(0,0,1),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1)];g2=g+[(1,1,1),(-1,-1,1),(1,-1,1),(-1,1,1)]
    g3=[(1,0,0),(0,1,0),(1,-1,0),(0,0,1),(-1,0,1),(0,-1,1)]
    print(f'{nm:12s} min T {T.min():.5f} minT3 {T3.min():.5f} | line D(x),D(2x),D(3x): {fam(0,f0)} | 1 root simple {fam(1,f1)} rich {fam(1,f2)} | hidden simple {fam(0,h1,(1,))} rich {fam(0,h2,(1,))} | 2 roots graph {fam(2,g3)} B3 {fam(2,g)} rich {fam(2,g2)}',flush=True)
for nm in sys.argv[1:]: run(nm)
