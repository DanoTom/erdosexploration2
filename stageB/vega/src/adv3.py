"""adversary over real weights; strategies see one level cut (any letter boundary, best one)"""
import sys,time
from adv2 import setup,linprog
from g import *
rng=np.random.default_rng(int(sys.argv[1])); secs=float(sys.argv[2]); L_=int(sys.argv[3]); ncut=int(sys.argv[4])
n,let,adj,I_,_,_=setup(L_); M=Model(ncut+1)
CUT=[]
for cs in itertools.combinations(range(1,L_),ncut):
    B=np.zeros((M.n,n)); blk=[sum(i>=c for c in cs) for i in range(L_)]
    for i in range(8): B[i,i]=1
    for i in range(L_): B[M.idx(let[i],blk[i]),8+i]=1
    Es=np.zeros((M.np,n,n))
    for k,(p,q) in enumerate(M.pairs):
        for i in range(L_):
            for j in range(L_):
                if B[p,8+i] and B[q,8+j] and adj[8+i,8+j]: Es[k,8+i,8+j]=Es[k,8+j,8+i]=1
    CUT.append((cs,B,Es))
def evalall(W,K=8,it=16):
    rows=[]
    for cs,B,Es in CUT:
        w=B@W; e=np.array([W@E@W/2 for E in Es]); gE=[E@W for E in Es]
        for v,g,ce,tag in M.ev(w,e,K,it,int(rng.integers(1<<30))): rows.append((v,B.T@g+sum(c*x for c,x in zip(ce,gE)),(cs,)+tag))
    rows.sort(key=lambda r:r[0]); return rows[:60]
def reval(tags,W):
    out=[]
    for tag in tags:
        cs=tag[0]; B,Es=next((b,e) for c,b,e in CUT if c==cs); w=B@W; e=np.array([W@E@W/2 for E in Es])
        if tag[1]=='o': Mq,ce=M.qorder(tag[2],tag[3]); out.append((w@Mq@w+ce@e,B.T@(2*Mq@w)+sum(c*(E@W) for c,E in zip(ce,Es)),tag))
    return out
def climb(W,rad=.05,its=60):
    pool=evalall(W); cur=pool[0][0]
    for it in range(its):
        A=np.vstack([np.hstack([I_,np.zeros((len(I_),1))]),[np.concatenate([-g,[1]]) for v,g,_ in pool]]); b=np.concatenate([[.4]*len(I_),[v-g@W for v,g,_ in pool]])
        r=linprog([0]*n+[-1],A_ub=A,b_ub=b,A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(max(0,x-rad),x+rad) for x in W]+[(None,None)],method='highs')
        if r.status!=0: rad/=3
        else:
            W2=np.clip(r.x[:n],0,None); W2/=W2.sum(); new=evalall(W2); v=new[0][0]
            if v>cur+1e-8: W,cur=W2,v; pool=new; rad=min(.1,rad*1.5)
            else: pool=pool+reval([x[2] for x in new],W); rad/=2
        if rad<1e-5: break
    return cur,W
if __name__=="__main__":
    t0=time.time(); H=[]; best=-9
    while time.time()-t0<secs:
        pts=[linprog(rng.normal(size=n),A_ub=I_,b_ub=[.4]*len(I_),A_eq=[[1]*n],b_eq=[1],bounds=[(0,None)]*n).x for _ in range(2)]
        l=rng.uniform(); c,W=climb(l*pts[0]+(1-l)*pts[1]); r=evalall(W,8,200)[0][0]; H.append(r)
        if r>best+1e-7: best=r; print("%.6f"%r,{(N0[i] if i<8 else 'rtu'[let[i-8]]+str((i-8)//3)):round(float(x),4) for i,x in enumerate(W) if x>1e-5},flush=True)
    print(len(H),"starts, top",np.round(np.sort(H)[-10:],6))
