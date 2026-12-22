import ctypes, numpy as np, itertools
G=ctypes.CDLL('./libgen.so'); D=ctypes.POINTER(ctypes.c_double); I=ctypes.POINTER(ctypes.c_int); G.g_gval.restype=ctypes.c_double; G.g_qval.restype=ctypes.c_double
N0=['a','b','c','u','v','w','x','y']
from arr import OE,adjI
def P(a): return a.ctypes.data_as(D)
def Q(a): return a.ctypes.data_as(I)
POLY=0
def poly(x):
    global POLY; POLY=x; G.set_poly(x)
class Model:
    """levels+1 blocks per class"""
    def __init__(s,nb):
        s.nb=nb; s.names=N0+[X+str(j) for X in 'RTU' for j in range(nb)]; n=s.n=8+3*nb; A=np.zeros((n,n),np.int32); s.np=3*nb
        s.idx=lambda K,j: 8+K*nb+j
        for p,q in OE: A[N0.index(p),N0.index(q)]=1
        for z,k in adjI.items():
            for j in range(nb): i=s.idx('RTU'.index(k),j); A[N0.index(z),i]=A[i,N0.index(z)]=1
        s.pairs=[]
        for K in range(3):
            for j in range(nb):
                for k in range(nb):
                    p,q=s.idx(K,j),s.idx((K+1)%3,k)
                    if j<k: A[p,q]=A[q,p]=1
                    elif j==k: A[p,q]=2+len(s.pairs); A[q,p]=1; s.pairs.append((p,q))
        s.A=np.ascontiguousarray(A); s.full=((A==1)&(A.T==1)).astype(float); s.base=np.array([s.idx(K,j) for K in range(3) for j in range(nb)],np.int32)
    def orders(s,w,e,it=40,seed=1,K=12):
        st=s.n+2; out=np.zeros(st*K,np.int32); v=np.zeros(K); n=G.g_search(s.n,Q(s.A),P(w),P(e),it,seed,K,Q(out),P(v),Q(s.base),len(s.base))
        return [(v[k],tuple(int(x) for x in out[st*k+2:st*k+2+out[st*k]]),int(out[st*k+1])) for k in range(n)]
    def blocks(s,w,e,K=12):
        out=np.zeros(K,np.int32); v=np.zeros(K); n=G.g_blocks(s.n,Q(s.A),P(w),P(e),K,Q(out),P(v)); return [(v[k],int(out[k])>>5,int(out[k])&31) for k in range(n)]
    def qorder(s,o,O):
        n=s.n; M=np.zeros((n,n)); ce=np.zeros(s.np); oo=np.array(o,np.int32); G.g_gval(n,Q(s.A),Q(oo),len(o),P(np.zeros(n)),P(np.zeros(s.np)),P(M),P(ce))
        S=np.zeros(n); S[list(o)]=1; a=.3*np.ones(n)-np.array([O>>i&1 for i in range(n)],float); M=-M+np.outer(S,a); return (M+M.T)/2,-ce
    def ev(s,w,e,K=12,it=40,seed=1):
        r=[]; one=np.ones(s.n)
        for v,o,O in s.orders(w,e,it,seed,K):
            M,ce=s.qorder(o,O); r.append((v,2*M@w,ce,('o',o,O)))
        for v,T,p in s.blocks(w,e,K):
            t=np.array([T>>i&1 for i in range(s.n)],float); M=np.triu(s.full*np.outer(t,t)); ce=np.zeros(s.np); rem=.5*w.sum()-t@w; x=s.full[p]*t; X=x@w; y=0
            pk=[]
            if POLY: x=(((s.A[p]!=0)|(s.A[:,p]!=0)).astype(float))*t; X=x@w
            for k,(i,j) in enumerate(s.pairs):
                if t[i] and t[j]: ce[k]=1
                if not POLY and ((i==p and t[j]) or (j==p and t[i])): pk.append(k); y+=e[k]
            th=rem/w[p]; g=(M+M.T)@w+rem*x+X*(.5-t)+y/w[p]*(.5-t); g[p]-=th*y/w[p]
            for k in pk: ce[k]+=th
            r.append((v-.02,g-.04*w.sum()*one,ce,('b',T,p)))
        return r
