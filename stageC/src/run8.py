import sys;sys.path.insert(0,''+__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'')
from atoms import *; import pickle
b0=float(sys.argv[1]);bud=float(sys.argv[2]);seed=int(sys.argv[3]);tag=sys.argv[4]; pool=sys.argv[5] if len(sys.argv)>5 else None
D,T4=load(8,'z8',[4]); _,T=load(7,'x7a',[1,2]); T=lift(T,'z8',8,D['m'])+T4
if tag.startswith('L'): T=linear_only(T)
print([(t.k,t.nm) for t in T],flush=True)
if pool:
    P=pickle.load(open(pool,'rb'))
    for t,(X,b) in zip(T,P): t.pts,t.b=X,b
rng=np.random.default_rng(seed); T0=time.time(); r,inf=decide(D,T,b0,rng,budget=bud,log=sys.stdout,cap=900,seeds=300)
print(f'N=8 b0={b0} feasible={r}',inf[1:] if not r else '',round(time.time()-T0),flush=True)
pickle.dump([(t.pts,t.b) for t in T],open(f'pool_{tag}.pkl','wb'))
if r: np.save(f'y8_{tag}.npy',inf[:D['m']])
else: pickle.dump(inf,open(f'dual_{tag}.pkl','wb'))
