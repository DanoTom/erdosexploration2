# Attack a numerical exclusion of fine_run.py: larger search for min P over K, other seeds.  usage: recheck_fine.py run.pkl.end spec N dir rounds seed [out.pkl: points found + centre, to resume fine_run with CENTER=]
from fine_run import *
if __name__=='__main__':
    q=pickle.load(open(sys.argv[1],'rb'));b0=q['b0'];D,T=buildf(sys.argv[2],int(sys.argv[3]),sys.argv[4]);P,f,W=q['best'];rlo=8*b0;dv=f-classmasses(T,W,rlo,.4);rng=np.random.default_rng(int(sys.argv[6]));W=list(W);cur=[X for X in q['pts']]
    for r in range(int(sys.argv[5])):
        for i,(t,p) in enumerate(zip(T,P)):
            w=p[t.ids];X=cur[i];pv=t.phi(X)@p;S=np.unique(np.r_[np.argsort(pv)[:150],rng.integers(len(X),size=100)]);Z=X[S]*np.exp(rng.normal(size=(len(S),t.dim))*rng.choice([0,.05,.2],size=(len(S),1)));Z[:,:t.r]/=Z[:,:t.r].sum(1,keepdims=True)
            Y,V=t.improve(Z,w,b0,rng,rlo,.4,25,rng.choice([.03,.1]));Y2,V2=t.fresh(b0,rng,500,rlo,.4,w,20,.1);Y=np.vstack([Y,Y2]);V=np.r_[V,V2];W[i]=min(W[i],V.min());cur[i]=np.vstack([X,Y[np.argsort(V)[:300]]])
        print(f'round {r}: claimed f {f:.3e} -> {dv+classmasses(T,W,rlo,.4):.3e}  W {np.round(W,5)}',flush=True)
        if len(sys.argv)>7:
            lam=np.concatenate([p*np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9) for t,p in zip(T,P)]);pickle.dump(dict(b0=b0,pts=cur,y=q.get('y'),best=(P,dv+classmasses(T,W,rlo,.4),W),center=(lam,dv+classmasses(T,W,rlo,.4)),cdual=dv),open(sys.argv[7],'wb'))
