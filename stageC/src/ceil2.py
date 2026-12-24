# sup over weighted cores of min( all 2-root halves , 2K2-root halves )
import sys;sys.path.insert(0,''+__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'')
from ceiling import *
def tuples(A):
    n=len(A);L=[(i,j,j,i) for i in range(n) for j in range(i)]
    for i,j in itertools.combinations(range(n),2):
        if A[i,j]:
            for k,l in itertools.combinations(range(i+1,n),2):
                if A[k,l] and not(A[i,k] or A[i,l] or A[j,k] or A[j,l]): L.append((i,j,k,l))
    return np.array(L,dtype=np.int64)
def climbw(A,rng,T):
    tup=tuples(A);n=len(A);t0=time.time();B=(0,None)
    while time.time()-t0<T:
        w=np.ones(n)/n if B[1] is None else rng.dirichlet(np.ones(n)*rng.choice([.5,2])); f,_=vk(w,A,tup,-1.);st=.3;bad=0
        while bad<400 and time.time()-t0<T:
            z=w*np.exp(st*rng.normal(size=n)*(rng.random(n)<rng.random())); z/=z.sum(); g,a=vk(z,A,tup,f)
            if g>f+1e-9: w,f=z,g; st=min(st*1.5,.5);bad=0
            else:
                st=max(st*.97,1e-4);bad+=1
                if a>0: tup[[0,a]]=tup[[a,0]]
        if f>B[0]: B=(f,w)
    return B
if __name__=='__main__':
    rng=np.random.default_rng(5); G=named()
    G['C16_1_4_7']=circ(16,{1,4,7}); G['C14']=circ(14,{1,4,6}) ; G['Q5_16']=cayley2(4,{1,2,4,8}); G['MClebschless']=cayley2(4,{1,2,4,8,15})[1:,1:]
    for S in [(6,(1,2,4,8,16,32,63)),(5,(1,2,4,8,16,31,)),(5,(1,2,4,8,16,15,)) ]: G['cay%d_%d'%(S[0],len(S[1]))]=cayley2(S[0],set(S[1]))
    # random maximal sum-free circulants
    for n in range(12,24):
        for _ in range(2):
            S=set(); 
            for x in rng.permutation(np.arange(1,n//2+1)):
                U=S|{int(x)}; F=U|{(n-u)%n for u in U}
                if all((a+b)%n not in F for a in F for b in F): S=U
            G[f'circ{n}{sorted(S)}']=circ(n,S)
    for g,A in G.items():
        if len(A)>33 or np.trace(np.linalg.matrix_power(A,3)): continue
        f,w=climbw(A,rng,1.6); print(f'{f:.5f} {g}',flush=True)
