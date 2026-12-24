import sys;sys.path.insert(0,''+__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'')
from ceiling import *
from collections import defaultdict
def types(A,k):
    d=defaultdict(list)
    for t in itertools.combinations(range(len(A)),k):
        s=A[np.ix_(t,t)]; d[(int(s.sum()//2),tuple(sorted(s.sum(0).tolist())))].append(t)
    return d
def pats(s):
    k=len(s); return sum(1 for q in range(1<<k) if all(not(q>>i&1 and q>>j&1 and s[i][j]) for i in range(k) for j in range(i)))
G=named()
for g in ['C5','Petersen','Clebsch','Grotzsch','C13_1_5']:
    A=G[g];w=np.ones(len(A))/len(A)
    for k in (2,3,4,5):
        if k==5 and g!='Clebsch': continue
        out=[]
        for ty,L in sorted(types(A,k).items()):
            L=L[:400]; s=A[np.ix_(L[0],L[0])]; out.append(f'{ty[0]}e{"".join(map(str,ty[1]))}[{pats(s)}p]={vk(w,A,np.array(L,dtype=np.int64),-1.)[0]:.5f}')
        print(g,k,' '.join(out),flush=True)
