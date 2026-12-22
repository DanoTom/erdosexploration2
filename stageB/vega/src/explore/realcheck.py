"""sanity test of the reduction on real weighted words (exact rationals): every claimed inequality and every strategy bound.
Independent of g.py/gen.cpp: costs are computed on the explicit graph of the word."""
import random, itertools, sys
from fractions import Fraction as Fr
from model import build
M=build(2,'half'); n,m=M['n'],M['m']; rnd=random.Random(int(sys.argv[1])); N=int(sys.argv[2])
OE=['av','aw','bu','bw','cu','cv','xa','xb','xc','yu','yv','yw','xy']; NM='abcuvwxy'; TY={'a':0,'u':0,'b':1,'v':1,'c':2,'w':2}
def ext_adj(p,q): return p+q in OE or q+p in OE
def graph(word):
    V=[('o',z) for z in NM]+[('i',t,k) for k,t in enumerate(word)]
    def adj(p,q):
        if p[0]=='o' and q[0]=='o': return ext_adj(p[1],q[1])
        if p[0]=='o': return TY.get(p[1])==q[1]
        if q[0]=='o': return TY.get(q[1])==p[1]
        if p[2]>q[2]: p,q=q,p
        return p[2]<q[2] and q[1]==(p[1]+1)%3
    return V,adj
bad=0; mn={}
for it in range(N):
    L=rnd.randint(1,14); word=[rnd.randrange(3) for _ in range(L)] if rnd.random()<.5 else [i%3 for i in range(L)]
    iw=[Fr(rnd.choice([0,1,1,2,3,5,8])) for _ in word]; ow=[Fr(rnd.choice([0,0,1,2,5])) for _ in NM]
    rho=sum(iw)
    # split at half of the interior mass
    w2=[];x2=[];lev=[];acc=Fr(0)
    for t,x in zip(word,iw):
        if acc<rho/2<acc+x: w2+=[t,t];x2+=[rho/2-acc,acc+x-rho/2];lev+=[0,1]
        else: w2.append(t);x2.append(x);lev.append(0 if acc+x<=rho/2 else 1)
        acc+=x
    V,adj=graph(w2); W=ow+x2; s=sum(W)
    if s==0: continue
    blk=list(range(8))+[8+2*t+l for t,l in zip(w2,lev)]; B=[sum(W[i] for i in range(len(V)) if blk[i]==b) for b in range(n)]
    assert B[8]+B[10]+B[12]==B[9]+B[11]+B[13]
    # full / partial / no adjacency between blocks agrees with the word
    e=[Fr(0)]*m; pr={frozenset(p):k for k,p in enumerate(M['pairs'])}
    for i in range(len(V)):
        for j in range(i):
            a,b=blk[i],blk[j]; k=pr.get(frozenset((a,b))) if a!=b else None
            if k is not None: e[k]+=W[i]*W[j]*adj(V[i],V[j])
            else: assert adj(V[i],V[j])==bool(M['F'][a][b]),(V[i],V[j])
    # the quadratic constraints need: every independent set has weight <= 2/5 s; use s' = 5/2 * alpha instead (scale the constant)
    nb=[sum(1<<j for j in range(len(V)) if adj(V[i],V[j])) for i in range(len(V))]
    best=Fr(0)
    def mis(i,ban,cur):
        global best
        if cur+sum(W[i:],Fr(0))<=best: return
        if i==len(V): best=cur; return
        if not ban>>i&1: mis(i+1,ban|nb[i],cur+W[i])
        mis(i+1,ban,cur)
    mis(0,0,Fr(0)); alpha=best
    # replace the constant (2/5)s by alpha: constraint(alpha) = constraint + w_i*(scale*alpha - scale*2/5*s); scale 5 for type 1, 10 for type 2
    for idx,(d,c) in enumerate(M['quad']):
        v=sum(x*B[i]*B[j] for (i,j),x in d.items())+sum(x*y for x,y in zip(c,e))
        if m<=idx<len(M['quad'])-2:
            q=(idx-m)//9; r=(idx-m)%9; i=8+2*(q//2)+q%2; sc=5 if r<3 else 10
            v+=B[i]*sc*(alpha-Fr(2,5)*s)
        if v<0: bad+=1; print("VIOLATION",idx,v)
        if v==0: mn[idx]=mn.get(idx,0)+1
    for j in range(2):   # triple inequality
        for K in range(3):
            A,Bb,D=(8+2*((K+t)%3)+j for t in range(3)); g=lambda p,q:B[p]*B[q]-e[pr[frozenset((p,q))]]
            if B[D]>0:
                q,ss=B[A]/B[D],B[Bb]/B[D]
                if g(A,Bb)+q*g(Bb,D)+ss*g(D,A)<B[A]*B[Bb]: bad+=1; print("VIOLATION triple")
print("configurations",N,"violations",bad,"constraints attained with equality",len(mn),"of",len(M['quad']))
