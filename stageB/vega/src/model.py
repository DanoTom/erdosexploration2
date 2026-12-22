"""model.py nb rule [sym] > model.txt : finite problem for Vega graphs of every index (search side, not trusted)
rule: half | alpha | none"""
import sys, itertools
OUTN=['a','b','c','u','v','w','x','y']; IN='RTU'
OE=['av','aw','bu','bw','cu','cv','xa','xb','xc','yu','yv','yw','xy']; ADJ={'a':0,'u':0,'b':1,'v':1,'c':2,'w':2}
OUT={0:['au','ay','ux'],1:['bv','by','vx'],2:['cw','cy','wx']}
def build(nb,rule,sym=1):
    n=8+3*nb; ix=lambda K,j:8+3*0+K*nb+j; names=OUTN+[IN[K]+str(j) for K in range(3) for j in range(nb)]
    F=[[0]*n for _ in range(n)]
    def e(p,q): F[p][q]=F[q][p]=1
    for s in OE: e(OUTN.index(s[0]),OUTN.index(s[1]))
    for z,K in ADJ.items():
        for j in range(nb): e(OUTN.index(z),ix(K,j))
    pairs=[]
    for K in range(3):
        for j in range(nb):
            for l in range(nb):
                if j<l: e(ix(K,j),ix((K+1)%3,l))
    for j in range(nb):
        for K in range(3): pairs.append((ix(K,j),ix((K+1)%3,j)))
    m=len(pairs); anyA=[[F[i][j] for j in range(n)] for i in range(n)]
    for p,q in pairs: anyA[p][q]=anyA[q][p]=1
    nbm=[sum(1<<j for j in range(n) if anyA[i][j]) for i in range(n)]; ind=[]
    for S in range(1,1<<n):
        cov=S; ok=True; t=S
        while t:
            i=(t&-t).bit_length()-1; t&=t-1
            if nbm[i]&S: ok=False;break
            cov|=nbm[i]
        if ok and cov==(1<<n)-1: ind.append(S)
    forms=[[int(i==j) for j in range(n)] for i in range(n)]+[[2-5*(S>>i&1) for i in range(n)] for S in ind]
    if rule=='half':
        assert nb==2
        h=[0]*n
        for K in range(3): h[ix(K,0)]=-1; h[ix(K,1)]=1
        forms+=[h,[-x for x in h]]
    # automorphisms: type permutations (reflections reverse the levels) x side swap
    auts=[]
    for perm in itertools.permutations(range(3)):
        inv=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))%2
        for sw in (0,1):
            g=[0]*n
            for z,K in ADJ.items():
                side='abc' if z in 'abc' else 'uvw'; side2=side if not sw else ('uvw' if side=='abc' else 'abc')
                g[OUTN.index(z)]=OUTN.index(side2[perm[K]])
            g[6],g[7]=(6,7) if not sw else (7,6)
            for K in range(3):
                for j in range(nb): g[ix(K,j)]=ix(perm[K],nb-1-j if inv else j)
            assert all(F[i][j]==F[g[i]][g[j]] for i in range(n) for j in range(n)); assert {frozenset((g[p],g[q])) for p,q in pairs}=={frozenset(t) for t in pairs}
            auts.append(g)
    if sym:
        A=auts
        order=list(range(n)) if sym==1 else list(range(8,n))+list(range(8))
        while len(A)>1:
            best=max(order,key=lambda a:(len({g[a] for g in A}),-order.index(a)))
            for b in sorted({g[best] for g in A}-{best}): v=[0]*n; v[best]=1; v[b]=-1; forms.append(v)
            A=[g for g in A if g[best]==best]
    # quadratic constraints C(z,e) >= 0 : (dict pair->coef, list e coefs)
    Q=[]
    def add(d,c): Q.append((d,c))
    for k,(p,q) in enumerate(pairs): add({(min(p,q),max(p,q)):1},[-int(t==k) for t in range(m)])
    def lin(i,row,ec):   # w_i * row(w) + ec.e >= 0
        d={}
        for j,v in enumerate(row):
            if v: t=(min(i,j),max(i,j)); d[t]=d.get(t,0)+v
        add(d,ec)
    for K in range(3):
        for j in range(nb):
            i=ix(K,j)
            for z in OUT[K]:
                row=[2]*n
                for q in z: row[OUTN.index(q)]-=5
                for t in range(8,n):
                    if F[i][t]: row[t]-=5
                lin(i,row,[-5*int(i in pr) for pr in pairs])
            for sgn in (1,-1):
                Y=(K+sgn)%3; pr=(i,ix(Y,j)) if sgn==1 else (ix(Y,j),i); k=pairs.index(pr)
                for z in OUT[(K-sgn)%3]:
                    row=[4]*n; row[i]-=5
                    for l in range(nb):
                        if (l>j) if sgn==1 else (l<j): row[ix(K,l)]-=10
                        if (l<=j) if sgn==1 else (l>=j): row[ix(Y,l)]-=10
                    for q in z: row[OUTN.index(q)]-=10
                    lin(i,row,[10*int(t==k) for t in range(m)])
    for j in range(nb):
        B=[ix(K,j) for K in range(3)]; d={}
        for a in B:
            for b in B:
                if a<=b: d[a,b]=1 if a==b else 2
        add(d,[-4*int(p in B) for p,q in pairs])
    return dict(n=n,m=m,names=names,F=F,pairs=pairs,forms=forms,quad=Q,auts=auts,ind=ind)
if __name__=="__main__":
    M=build(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 1); n,m=M['n'],M['m']
    print(n,m,len(M['forms']),len(M['quad']))
    for r in M['F']: print(*r)
    for p,q in M['pairs']: print(p,q)
    for f in M['forms']: print(*f)
    for d,c in M['quad']: print(*[d.get((i,j),0) for i in range(n) for j in range(i,n)],*c)
    print(M['names'],len(M['ind']),file=sys.stderr)
