"""relaxed problem: masses (8+3*nb) and e's (3*nb) with provable inequalities only"""
import sys,time
from scipy.optimize import linprog
from g import *
import os,g as gm
POLY_=int(os.environ.get('POLY','0')); TRI=os.environ.get('TRI','cubic'); gm.poly(POLY_)
class Rel:
    def __init__(s,nb,rule):
        M=s.M=Model(nb); n=s.n=M.n; m=s.m=M.np; s.N=n+m
        any_=(M.A!=0)|(M.A.T!=0); nbm=[sum(1<<j for j in range(n) if any_[i,j]) for i in range(n)]; out=[]
        def go(R,Pm,X):
            if not Pm and not X: out.append([1. if R>>i&1 else 0 for i in range(n)]); return
            u=max((i for i in range(n) if (Pm|X)>>i&1),key=lambda i:bin(Pm&~nbm[i]).count('1')); c=Pm&(nbm[u]|1<<u)
            while c:
                v=(c&-c).bit_length()-1; c&=c-1; keep=~nbm[v]&~(1<<v); go(R|1<<v,Pm&keep,X&keep); Pm&=~(1<<v); X|=1<<v
        go(0,(1<<n)-1,0); s.ind=np.array(out)
        # quadratic inequalities  z^T H z + c.e <= 0  (z masses), homogeneous
        s.H=[]; ONE=np.ones(n)
        def add(H,c): s.H.append(((H+H.T)/2,c))
        OUT={0:[('a','u'),('a','y'),('u','x')],1:[('b','v'),('b','y'),('v','x')],2:[('c','w'),('c','y'),('w','x')]}
        for K in range(3):
            for j in range(nb):
                i=M.idx(K,j)
                for z in OUT[K]:
                    H=np.zeros((n,n)); c=np.zeros(m); H[i]-=.4*ONE
                    for q in z: H[i,N0.index(q)]+=1
                    for t in range(8,n):
                        if M.full[i,t]: H[i,t]+=1
                    for k,(p,q) in enumerate(M.pairs):
                        if i in (p,q): c[k]=1
                    add(H,c)
                # forward arc from K_j point: own later mass + next class up to level ; outer nonadjacent to K and K+1 -> class K+2 pair
                # K_j^2/2 + K_j*(K_{>j}) + K_j*sum_{l<j}Y_l + (K_j Y_j - e) + K_j*outer <= 2/5 K_j
                Y=(K+1)%3; k=M.pairs.index((i,M.idx(Y,j)))
                for z in OUT[(K+2)%3]:
                    H=np.zeros((n,n)); c=np.zeros(m); H[i]-=.4*ONE; H[i,i]+=.5
                    for l in range(j+1,nb): H[i,M.idx(K,l)]+=1
                    for l in range(j+1): H[i,M.idx(Y,l)]+=1
                    for q in z: H[i,N0.index(q)]+=1
                    c[k]=-1; add(H,c)
                # backward arc from K_j point: own earlier + prev class at level >= : X_{>=}
                X=(K+2)%3; k=M.pairs.index((M.idx(X,j),i))
                for z in OUT[(K+1)%3]:
                    H=np.zeros((n,n)); c=np.zeros(m); H[i]-=.4*ONE; H[i,i]+=.5
                    for l in range(j): H[i,M.idx(K,l)]+=1
                    for l in range(j,nb): H[i,M.idx(X,l)]+=1
                    for q in z: H[i,N0.index(q)]+=1
                    c[k]=-1; add(H,c)
        tri=[[next(k for k,(p,q) in enumerate(M.pairs) if p==M.idx(K,j) and q==M.idx((K+1)%3,j)) for K in range(3)] for j in range(nb)]
        if TRI=='mantel':
            for j in range(nb):
                v=np.zeros(n); c=np.zeros(m)
                for K in range(3): v[M.idx(K,j)]=.5; c[tri[j][K]]=1
                add(-np.outer(v,v),c)
        s.HM=np.array([h for h,_ in s.H]); s.HC=np.array([c for _,c in s.H])
        s.tri=[[next(k for k,(p,q) in enumerate(M.pairs) if p==M.idx(K,j) and q==M.idx((K+1)%3,j)) for K in range(3)] for j in range(nb)]
        r=np.zeros(n); Ae=[]
        s.Au=[]
        if rule=='half':
            for K in range(3): r[M.idx(K,0)]=-1; r[M.idx(K,1)]=1
            Ae=[r]
        elif rule.startswith('med'):
            K='RTU'.index(rule[3]); r[M.idx(K,0)]=-1; r[M.idx(K,1)]=1; Ae=[r]
        elif rule=='third':
            for a,b in ((0,1),(1,2)):
                r=np.zeros(n)
                for K in range(3): r[M.idx(K,a)]=-1; r[M.idx(K,b)]=1
                Ae.append(r)
        s.Ae=Ae
    def quad(s,z,e):
        """constraint values & gradients (z part, e part)"""
        v=np.einsum('kij,i,j->k',s.HM,z,z)+s.HC@e; gz=2*np.einsum('kij,j->ki',s.HM,z); return v,gz,s.HC
    def cons(s,z,e):
        A=[];b=[]; v,gz,ge=s.quad(z,e); x=np.concatenate([z,e])
        for i in range(len(v)): g=np.concatenate([gz[i],ge[i]]); A.append(g); b.append(g@x-v[i])
        for k,(p,q) in enumerate(s.M.pairs): g=np.zeros(s.N); g[s.n+k]=1; g[p]=-z[q]; g[q]=-z[p]; A.append(g); b.append(-z[p]*z[q])
        for j,(k1,k2,k3) in enumerate(s.tri if TRI=='cubic' else []):
            R,T,U=(s.M.idx(K,j) for K in range(3)); g=np.zeros(s.N); f=e[k1]*z[U]+e[k2]*z[R]+e[k3]*z[T]-2*z[R]*z[T]*z[U]
            g[s.n+k1]=z[U]; g[s.n+k2]=z[R]; g[s.n+k3]=z[T]; g[U]=e[k1]-2*z[R]*z[T]; g[R]=e[k2]-2*z[T]*z[U]; g[T]=e[k3]-2*z[R]*z[U]; A.append(g); b.append(g@x-f)
        return np.array(A),np.array(b)
    def viol(s,z,e):
        v,_,_=s.quad(z,e); m=max(v.max(),max(e[k]-z[p]*z[q] for k,(p,q) in enumerate(s.M.pairs)),(s.ind@z).max()-.4)
        for j,(k1,k2,k3) in enumerate(s.tri if TRI=='cubic' else []):
            R,T,U=(z[s.M.idx(K,j)] for K in range(3)); m=max(m,e[k1]*U+e[k2]*R+e[k3]*T-2*R*T*U)
        return m
    def run(s,seed,secs,verbose=1,K=12):
        rng=np.random.default_rng(seed); t0=time.time(); res=[]; best=-9; n,N=s.n,s.N
        while time.time()-t0<secs:
            f=lambda:linprog(rng.normal(size=n),A_ub=s.ind,b_ub=[.4]*len(s.ind),A_eq=np.vstack([np.ones((1,n))]+s.Ae),b_eq=[1]+[0]*len(s.Ae),bounds=[(0,None)]*n).x
            l=rng.uniform(); z=l*f()+(1-l)*f(); e=np.array([z[p]*z[q] for p,q in s.M.pairs])*rng.uniform(.2,.6); x=np.concatenate([z,e]); mu=2.
            merit=lambda x,rows: rows[0][0]-mu*max(0,s.viol(x[:n],x[n:])-1e-9)
            rw=lambda x,it=24:sorted(((v,np.concatenate([g,ce]),t) for v,g,ce,t in s.M.ev(x[:n],x[n:],K,it,int(rng.integers(1<<30)))),key=lambda r:r[0])
            pool=rw(x); cur=merit(x,pool); rad=.05
            for it in range(90):
                C,cb=s.cons(x[:n],x[n:]); nc=len(C)
                # vars: x, t, slack sigma
                A=np.vstack([np.hstack([s.ind,np.zeros((len(s.ind),s.m+2))]),np.hstack([C,np.zeros((nc,1)),-np.ones((nc,1))]),[np.concatenate([-g,[1,0]]) for v,g,_ in pool]])
                b=np.concatenate([[.4]*len(s.ind),cb,[v-g@x for v,g,_ in pool]])
                Ae=np.hstack([np.vstack([np.ones((1,n))]+s.Ae),np.zeros((1+len(s.Ae),s.m+2))])
                r=linprog([0]*N+[-1,mu],A_ub=A,b_ub=b,A_eq=Ae,b_eq=[1]+[0]*len(s.Ae),bounds=[(max(0,y-rad),y+rad) for y in x]+[(None,None),(0,None)],method='highs')
                if r.status!=0: rad/=3
                else:
                    x2=np.clip(r.x[:N],0,None); new=rw(x2); v=merit(x2,new)
                    if v>cur+1e-8: x,cur=x2,v; pool=new; rad=min(.1,rad*1.5)
                    else:
                        for t in [r_[2] for r_ in new]:
                            if t[0]=='o': Mq,ce=s.M.qorder(t[1],t[2]); z,e=x[:n],x[n:]; pool.append((z@Mq@z+ce@e,np.concatenate([2*Mq@z,ce]),t))
                        rad/=2
                if rad<1e-5: break
            v=rw(x,300)[0][0]; vi=s.viol(x[:n],x[n:])
            if vi<1e-5:
                res.append(v)
                if v>best+1e-7:
                    best=v
                    if verbose: print("%.6f viol %.1e"%(v,vi),{nm:round(float(y),4) for nm,y in zip(s.M.names,x) if y>1e-5},'e',{s.M.names[p]+s.M.names[q]:round(float(y),4) for (p,q),y in zip(s.M.pairs,x[n:]) if y>1e-5},flush=True)
        print(s.M.nb,len(res),"starts, top",np.round(np.sort(res)[-8:],6)); return res
if __name__=="__main__": Rel(int(sys.argv[2]),sys.argv[1]).run(int(sys.argv[3]),float(sys.argv[4]))
