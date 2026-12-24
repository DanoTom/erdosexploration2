# Second search for the minimum of every P_sigma over K_{b0}: many random class masses, e optimised by cutting planes, then SLP polish.
# It never sees the points stored by the main run.  It is informative only for the types where it reproduces the claimed minimum.
# usage: randcheck.py spec dualfile seconds_per_type seed [type,type]
from classes import *
if __name__=='__main__':
    q=pickle.load(open(sys.argv[2],'rb'));b0=q['b0'];D,T=build(SPECS[sys.argv[1]]);P,f,W=q['best'][:3];sec=float(sys.argv[3]);rng=np.random.default_rng(int(sys.argv[4]));rlo,rhi=8*b0,.4;W2=[];only=sys.argv[5].split(',') if len(sys.argv)>5 else None
    for t,p,w0 in zip(T,P,W):
        if only and t.name not in only: W2.append(0.);continue
        w=p[t.ids]*t.cf;t0=time.time();X=lpseed(t,b0,rng,10**6,.4,rlo,rhi,w,sec*.25);V=np.array([pval(x,t.fac,w) for x in X]);raw=V.min();o=np.argsort(V);n=0;pool=[]
        def add(x):
            y,v=slp(t,x,w,b0,.4,rlo,rhi)[:2]
            if all(abs(v-u)>1e-7 for u,_ in pool): pool.append((v,y));pool.sort(key=lambda z:z[0]);del pool[25:]
        for i in np.r_[o[:len(o)//4],rng.permutation(o[len(o)//4:])].astype(int):
            if time.time()-t0>sec*.5: break
            add(X[i].copy());n+=1
        while time.time()-t0<sec:                      # hops: move the masses of a good point, re-solve in e, polish again
            x=pool[min(int(rng.exponential(5)),len(pool)-1)][1];m=x[:t.r].copy();k=rng.random()
            if k<.6: m=m*np.exp(rng.normal(size=t.r)*rng.choice([.05,.2,.6]))
            else: m=.5*m+.5*X[rng.integers(len(X))][:t.r]*rng.choice([.3,1,2])
            m/=m.sum()
            if len(t.g) and (t.G@m>t.g+1e-12).any(): continue
            e=emin(t,m,grad(t,np.r_[m,np.minimum(x[t.r:],epoly(t,m,.4,rlo,rhi)[2])],w)[t.r:],b0,.4,rlo,rhi)
            if e is not None: add(np.r_[m,e]);n+=1
        pol=pool[0][0] if pool else raw
        W2.append(min(0,pol));tag='LOWER' if pol<w0-1e-6 else 'reproduced' if pol<w0+.02*abs(w0)+1e-5 else 'NOT reproduced'
        print(f'{t.name:8s} samples {len(X)} raw {raw:.6f} polished({n}) {pol:.6f} claimed {w0:.6f} {tag}',flush=True)
    dv=f-classmasses(T,W,rlo,rhi);w3=[min(a,b) for a,b in zip(W,W2)];print(f'b0={b0} claimed f {f:.4e}; with the lower of both minima {dv+classmasses(T,w3,rlo,rhi):.4e}')
