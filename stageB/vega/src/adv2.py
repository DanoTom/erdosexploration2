"""adversary over real weights: 8 outer + inner word (rtu)^n ; strategies only see block masses and e's (block orders, block halves)"""
import sys,time,itertools
from adv import *
def setup(L_,start=0):
    let=[(start+i)%3 for i in range(L_)]   # 0 R 1 T 2 U
    n=8+L_
    adj=np.zeros((n,n),int)
    for p,q in OE: adj[N.index(p),N.index(q)]=1
    for i in range(L_):
        for z,k in adjI.items():
            if 'RTU'.index(k)==let[i]: adj[N.index(z),8+i]=adj[8+i,N.index(z)]=1
        for j in range(i+1,L_):
            if (let[j]-let[i])%3==1: adj[8+i,8+j]=adj[8+j,8+i]=1
    # maximal independent sets
    out=[]
    nb=[sum(1<<j for j in range(n) if adj[i,j]) for i in range(n)]
    def go(R,Pm,X):
        if not Pm and not X: out.append([1. if R>>i&1 else 0 for i in range(n)]); return
        u=max((i for i in range(n) if (Pm|X)>>i&1),key=lambda i:bin(Pm&~nb[i]).count('1'))
        c=Pm&(nb[u]|1<<u)
        while c:
            v=(c&-c).bit_length()-1; c&=c-1
            keep=~nb[v]&~(1<<v); go(R|1<<v,Pm&keep,X&keep); Pm&=~(1<<v); X|=1<<v
    go(0,(1<<n)-1,0)
    B=np.zeros((11,n)); 
    for i in range(8): B[i,i]=1
    for i in range(L_): B[8+let[i],8+i]=1
    Es=np.zeros((3,n,n))
    for i in range(L_):
        for j in range(i+1,L_):
            if adj[8+i,8+j]:
                a,b=let[i],let[j]; k=a if (b-a)%3==1 else None
                Es[a,8+i,8+j]=1   # a->a+1 : e[a]
    Es=Es+Es.transpose(0,2,1)
    return n,let,adj,np.array(out),B,Es
def agg(W,B,Es): return B@W, np.array([W@E@W/2 for E in Es])
def climb2(W,S,rad=.05,its=80):
    n,let,adj,I_,B,Es=S; w,e=agg(W,B,Es); rows=ev(w,e); cur=min(r[0] for r in rows)
    def lift(rs,W): 
        gE=[E@W for E in Es]; return [(v,B.T@g+sum(c*x for c,x in zip(ce,gE)),tag) for v,g,ce,tag in rs]
    pool=lift(rows,W)
    for it in range(its):
        A=np.array([np.concatenate([-g,[1]]) for v,g,_ in pool]); b=np.array([v-g@W for v,g,_ in pool])
        A=np.vstack([np.hstack([I_,np.zeros((len(I_),1))]),A]); b=np.concatenate([[.4]*len(I_),b])
        r=linprog([0]*n+[-1],A_ub=A,b_ub=b,A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(max(0,x-rad),x+rad) for x in W]+[(None,None)],method='highs')
        if r.status!=0: rad/=3
        else:
            W2=np.clip(r.x[:n],0,None); W2/=W2.sum(); w2,e2=agg(W2,B,Es); new=ev(w2,e2); v=min(x[0] for x in new)
            if v>cur+1e-9: W,cur=W2,v; pool=lift(new,W); rad=min(.1,rad*1.5)
            else:
                w,e=agg(W,B,Es); add=[]; seen=set(p[2] for p in pool)
                for x in new:
                    if x[3][0]=='o' and x[3] not in seen:
                        M,ce=qorder(x[3][1],x[3][2]); add.append((w@M@w+ce@e,2*M@w,ce,x[3]))
                pool=pool+lift(add,W); rad/=2
        if rad<1e-6: break
    return cur,W
if __name__=="__main__":
    S=setup(int(sys.argv[3]),int(sys.argv[4]) if len(sys.argv)>4 else 0); n,let,adj,I_,B,Es=S
    t0=time.time(); H=[]; best=-9
    while time.time()-t0<secs:
        pts=[linprog(rng.normal(size=n),A_ub=I_,b_ub=[.4]*len(I_),A_eq=[[1]*n],b_eq=[1],bounds=[(0,None)]*n).x for _ in range(2)]
        l=rng.uniform(); c,W=climb2(l*pts[0]+(1-l)*pts[1],S)
        w,e=agg(W,B,Es); r=min(x[0] for x in ev(w,e,14,1500)); H.append(r)
        if r>best+1e-7:
            best=r; print("%.6f"%r,{(N[i] if i<8 else 'rtu'[let[i-8]]+str((i-8)//3)):round(float(x),4) for i,x in enumerate(W) if x>1e-5},flush=True)
    print(len(H),"starts, top",np.round(np.sort(H)[-10:],6))
