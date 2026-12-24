# Lower limits of the method: for weighted graphs W, v_k(W)=min over k-tuples of roots of the best half that is
# constant on adjacency patterns.  sup_W v_k(W) is the best constant any k-root argument can prove.
import sys,numpy as np,itertools,time
from numba import njit
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from atoms import bval
@njit(cache=True)
def vk(w,A,tup,stop):
    n=len(w);best=1e9;arg=-1
    for t in range(len(tup)):
        k=tup.shape[1]; pid=-np.ones(1<<k,np.int64); pid[0]=0; c=1; lab=np.zeros(n,np.int64)
        for v in range(n):
            q=0
            for i in range(k):
                if A[v,tup[t,i]]: q|=1<<i
            if pid[q]<0: pid[q]=c;c+=1
            lab[v]=pid[q]
        m=np.zeros(c);E=np.zeros((c,c))
        for u in range(n):
            m[lab[u]]+=w[u]
            for v in range(n):
                if A[u,v]: E[lab[u],lab[v]]+=w[u]*w[v]
        b=bval(m,E[0,0],E,c,0.5)
        if b<best: best=b;arg=t
        if best<=stop: break
    return best,arg
def opt(A,k,rng,iters=3000,starts=3,T=20):
    n=len(A); tup=np.array(list(itertools.combinations(range(n),k)) if n>=k else [tuple(range(n))],dtype=np.int64); t0=time.time(); B=(0,None)
    for s in range(starts):
        w=np.ones(n)/n if s==0 else rng.dirichlet(np.ones(n)*2); f,_=vk(w,A,tup,-1.); st=.3
        for it in range(iters):
            z=w*np.exp(st*rng.normal(size=n)*(rng.random(n)<rng.random())); z/=z.sum(); g,a=vk(z,A,tup,f)
            if g>f: w,f=z,g; st=min(st*1.5,.5)
            else: st=max(st*.97,1e-4); 
            if a>0 and g<=f: tup[[0,a]]=tup[[a,0]]
            if time.time()-t0>T: break
        if f>B[0]: B=(f,w)
    return B
def circ(n,S): return np.array([[int((i-j)%n in S or (j-i)%n in S) for j in range(n)] for i in range(n)])
def cayley2(d,S): return np.array([[int(i^j in S) for j in range(1<<d)] for i in range(1<<d)])
def petersen():
    P=list(itertools.combinations(range(5),2)); return np.array([[int(not set(a)&set(b)) for b in P] for a in P])
def myc(A):
    n=len(A);M=np.zeros((2*n+1,2*n+1),int);M[:n,:n]=A;M[:n,n:2*n]=A;M[n:2*n,:n]=A;M[2*n,n:2*n]=1;M[n:2*n,2*n]=1;return M
def named():
    G={'C5':circ(5,{1}),'G3(Mobius8)':circ(8,{3,4}),'G4':circ(11,{4,5}),'Petersen':petersen(),'Clebsch':cayley2(4,{1,2,4,8,15}),'Grotzsch':myc(circ(5,{1})),
     'C13_1_5':circ(13,{1,5}),'C13_2_3_..':circ(13,{1,3,4}) ,'Q5fold':cayley2(5,{1,2,4,8,16,31}),'C16_1_4_7':circ(16,{1,4,7}),'C17_a':circ(17,{2,3,7,8}) ,'K5xprod':None}
    from sympy import isprime
    G={k:v for k,v in G.items() if v is not None and np.trace(np.linalg.matrix_power(v,3))==0}
    return G
if __name__=='__main__':
    rng=np.random.default_rng(3); ks=list(map(int,sys.argv[1].split(',')))
    for name,A in named().items():
        r=[]
        for k in ks: f,w=opt(A,k,rng,T=float(sys.argv[2])); r.append(f'k={k}: {f:.5f} (uniforme {vk(np.ones(len(A))/len(A),A,np.array(list(itertools.combinations(range(len(A)),k)),dtype=np.int64),-1.)[0]:.5f})')
        print(name,len(A),' '.join(r),flush=True)
