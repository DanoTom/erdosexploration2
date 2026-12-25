# sum-free unions of cyclotomic classes of F_q (index e), symmetric; T = min over nontrivial additive characters of avg(1-|arg|/pi)
import sys,itertools,numpy as np
def factor(q):
    p=2
    while p*p<=q and q%p: p+=1
    if q%p: p=q
    k=0;r=q
    while r%p==0: r//=p;k+=1
    return (p,k) if r==1 else None
def field(p,k):
    # find primitive polynomial by brute force; elements as ints base p; return powers of generator and add table on digits
    q=p**k
    if k==1:
        for g in range(2 if p>2 else 1,p):
            x=1;o=0;L=[]
            for i in range(p-1): L.append(x);x=x*g%p
            if len(set(L))==p-1: return np.array(L)[:,None]
    rng=itertools.product(range(p),repeat=k)
    for c in rng:
        if c[0]==0: continue
        v=[0]*k;v[0]=1;L=[];seen=set();ok=True
        for i in range(q-1):
            t=tuple(v)
            if t in seen: ok=False;break
            seen.add(t);L.append(t);h=v[-1];v=[(a+h*b)%p for a,b in zip([0]+v[:-1],c)]
        if ok and len(L)==q-1: return np.array(L)
def run(q,emax,dlo,dhi):
    pk=factor(q)
    if not pk: return []
    p,k=pk;L=field(p,k);key=p**np.arange(k);num=L@key;log=np.full(q,-1);log[num]=np.arange(q-1);out=[]
    # additive characters: exp(2 pi i <a,x>/p) over all a = nontrivial; <,> standard dot product covers all characters
    for e in range(2,emax+1):
        if (q-1)%e: continue
        cls=np.arange(q-1)%e; neg=log[((-L)%p)@key]
        # cyclotomic numbers: 1+C_i in C_j
        one=log[(L[None,0]+L)%p@key] if True else 0
        N=np.zeros((e,e),bool); nz=one>=0
        N[cls[nz],one[nz]%e]=True          # exists x in C_i with 1+x in C_j
        sh=neg[0]%e                        # class of -1
        ind=np.array([[1-2*min(v,p-v)/p for v in (L@a)%p] for a in L[:e]]) if False else None
        # T of class i under character a=g^j : exact integer sums
        M=(L[:e]@L.T)%p if k==1 else None
        S=set()
        for m in range(1,e+1):
            if not(dlo*q-1e-9<=m*(q-1)/e<=dhi*q+1e-9): continue
            for I in itertools.combinations(range(e),m):
                if I[0]!=0: continue
                Is=set(I)
                if {(i+sh)%e for i in I}!=Is: continue
                # sum-free: no a,b,c in I with g^a u + g^b v = g^c w  <=> 1+C_{b-a} meets C_{c-a}
                if any(N[(b-a)%e,(c-a)%e] for a in I for b in I for c in I): continue
                S.add(I)
        if not S: continue
        import math
        A=L if k>1 else L[:e]
        pr=(A@L.T)%p; fold=p-2*np.minimum(pr,p-pr)   # (1-2q)*p
        tab=np.array([fold[:,cls==i].sum(1) for i in range(e)])
        for I in S: out.append((tab[list(I)].sum(0).min()/p/q,q,e,I,len(I)*(q-1)/e/q))
    return out
if __name__=='__main__':
    lo,hi,emax=map(int,sys.argv[1:4]);R=[]
    for q in range(lo,hi): R+=run(q,emax,.16,.3334)
    R.sort(reverse=True)
    for r in R[:12]: print(f'T {r[0]:.5f} q {r[1]} e {r[2]} classes {r[3]} d {r[4]:.4f}')
    print('n sets',len(R))
