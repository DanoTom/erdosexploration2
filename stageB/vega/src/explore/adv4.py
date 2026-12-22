"""adversary: inner word = (rtu)^a | (rtu)^b, one fixed cut, extra linear rule. real weights."""
import sys,time
from scipy.optimize import linprog
from g import *
def word(a,b,nb=2):
    let=[i%3 for i in range(3*a)]+[i%3 for i in range(3*b)]; blk=[0]*(3*a)+[1]*(3*b); L_=len(let); n=8+L_
    adj=np.zeros((n,n),int)
    for p,q in OE: adj[N0.index(p),N0.index(q)]=1
    for i in range(L_):
        for z,k in adjI.items():
            if 'RTU'.index(k)==let[i]: adj[N0.index(z),8+i]=adj[8+i,N0.index(z)]=1
        for j in range(i+1,L_):
            if (let[j]-let[i])%3==1: adj[8+i,8+j]=adj[8+j,8+i]=1
    nbm=[sum(1<<j for j in range(n) if adj[i,j]) for i in range(n)]; out=[]
    def go(R,Pm,X):
        if not Pm and not X: out.append([1. if R>>i&1 else 0 for i in range(n)]); return
        u=max((i for i in range(n) if (Pm|X)>>i&1),key=lambda i:bin(Pm&~nbm[i]).count('1')); c=Pm&(nbm[u]|1<<u)
        while c:
            v=(c&-c).bit_length()-1; c&=c-1; keep=~nbm[v]&~(1<<v); go(R|1<<v,Pm&keep,X&keep); Pm&=~(1<<v); X|=1<<v
    go(0,(1<<n)-1,0)
    M=Model(2); B=np.zeros((M.n,n))
    for i in range(8): B[i,i]=1
    for i in range(L_): B[M.idx(let[i],blk[i]),8+i]=1
    Es=np.zeros((M.np,n,n))
    for k,(p,q) in enumerate(M.pairs):
        for i in range(L_):
            for j in range(L_):
                if B[p,8+i] and B[q,8+j] and adj[8+i,8+j]: Es[k,8+i,8+j]=Es[k,8+j,8+i]=1
    return n,let,blk,adj,np.array(out),M,B,Es
def rule(name,n,let,blk,I_):
    """returns Aub,bub,Aeq,beq"""
    L_=len(let); row=lambda f: np.array([0]*8+[f(let[i],blk[i],i) for i in range(L_)],float)
    if name=='none': return [],[],[],[]
    if name=='half': return [],[],[row(lambda l,b,i: 1 if b else -1)],[0]
    if name.startswith('med'): K='RTU'.index(name[3]); return [],[],[row(lambda l,b,i: (1 if b else -1) if l==K else 0)],[0]
    if name=='alpha':   # R2+T1+max(cw,cy,wx) type is the maximum over all level sets of all types ; here outer choice cw
        out=[]
        a0=3*sum(1 for i in range(L_) if blk[i]==0)//3
        sel=np.array([0]*8+[1 if (let[i]==0 and blk[i]) or (let[i]==1 and not blk[i]) else 0 for i in range(L_)],float); sel[N0.index('c')]=sel[N0.index('w')]=1
        for S in I_:
            if S[8:].sum()>0: out.append(S-sel)
        return out,[0]*len(out),[],[]
def run(name,a,b,seed,secs,verbose=1):
    rng=np.random.default_rng(seed); n,let,blk,adj,I_,M,B,Es=word(a,b); Au,bu,Ae,be=rule(name,n,let,blk,I_)
    AU=np.vstack([I_]+([np.array(Au)] if len(Au) else [])); BU=np.concatenate([[.4]*len(I_),bu]); AE=np.vstack([np.ones((1,n))]+([np.array(Ae)] if len(Ae) else [])); BE=np.concatenate([[1],be])
    def rows(W,K=12,it=24):
        w=B@W; e=np.array([W@E@W/2 for E in Es]); gE=[E@W for E in Es]
        r=[(v,B.T@g+sum(c*x for c,x in zip(ce,gE)),tag) for v,g,ce,tag in M.ev(w,e,K,it,int(rng.integers(1<<30)))]; r.sort(key=lambda x:x[0]); return r
    def reval(tags,W):
        w=B@W; e=np.array([W@E@W/2 for E in Es]); o=[]
        for t in tags:
            if t[0]=='o': Mq,ce=M.qorder(t[1],t[2]); o.append((w@Mq@w+ce@e,B.T@(2*Mq@w)+sum(c*(E@W) for c,E in zip(ce,Es)),t))
        return o
    t0=time.time(); H=[]; best=-9
    while time.time()-t0<secs:
        ps=[linprog(rng.normal(size=n),A_ub=AU,b_ub=BU,A_eq=AE,b_eq=BE,bounds=[(0,None)]*n) for _ in range(2)]
        if ps[0].status: print("infeasible"); return
        l=rng.uniform(); W=l*ps[0].x+(1-l)*ps[1].x; pool=rows(W); cur=pool[0][0]; rad=.05
        for it in range(60):
            A=np.vstack([np.hstack([AU,np.zeros((len(AU),1))]),[np.concatenate([-g,[1]]) for v,g,_ in pool]]); bb=np.concatenate([BU,[v-g@W for v,g,_ in pool]])
            r=linprog([0]*n+[-1],A_ub=A,b_ub=bb,A_eq=np.hstack([AE,np.zeros((len(AE),1))]),b_eq=BE,bounds=[(max(0,x-rad),x+rad) for x in W]+[(None,None)],method='highs')
            if r.status!=0: rad/=3
            else:
                W2=np.clip(r.x[:n],0,None); W2/=W2.sum(); new=rows(W2); v=new[0][0]
                if v>cur+1e-8: W,cur=W2,v; pool=new; rad=min(.1,rad*1.5)
                else: pool=pool+reval([x[2] for x in new],W); rad/=2
            if rad<1e-5: break
        r=rows(W,8,400)[0][0]; H.append(r)
        if r>best+1e-7:
            best=r
            if verbose: print("%.6f"%r,{(N0[i] if i<8 else 'rtu'[let[i-8]]+str((i-8)//3)+('|' if blk[i-8] else '')):round(float(x),4) for i,x in enumerate(W) if x>1e-5},flush=True)
    print(name,a,b,len(H),"starts, top",np.round(np.sort(H)[-8:],6))
if __name__=="__main__": run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))
