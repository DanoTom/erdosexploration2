# Independent check of a numerical exclusion: minimise every P_sigma over K_{b0} on a grid of class masses m, solving in e by
# cutting planes (global in e when P is linear in e, multistart linearisation otherwise), then polish the best grid points.
# usage: gridcheck.py spec dualfile step
from classes import *
if __name__=='__main__':
    q=pickle.load(open(sys.argv[2],'rb'));b0=q['b0'];D,T=build(SPECS[sys.argv[1]]);P,f,W=q['best'][:3];rng=np.random.default_rng(11);n=int(round(1/float(sys.argv[3])));rlo,rhi=8*b0,.4;W2=[]
    def grid(r,n):
        if r==1: yield (n,);return
        for i in range(n+1):
            for z in grid(r-1,n-i): yield (i,)+z
    for t,p,w0 in zip(T,P,W):
        w=p[t.ids]*t.cf;t0=time.time();best=[];tot=ok=0;nn=n if t.r>2 else 20*n
        if t.r>3: nn=max(8,n*2//3)
        for z in grid(t.r,nn):
            m=np.array(z,float)/nn;tot+=1
            if len(t.g) and (t.G@m>t.g+1e-12).any(): continue
            cap=epoly(t,m,.4,rlo,rhi)[2];bv=None
            for s in range(3):
                e=emin(t,m,rng.normal(size=len(cap))/np.maximum(cap,1e-3) if s else grad(t,np.r_[m,cap*.7],w)[t.r:],b0,.4,rlo,rhi)
                if e is None: break
                v=pval(np.r_[m,e],t.fac,w)
                for _ in range(6):
                    e2=emin(t,m,grad(t,np.r_[m,e],w)[t.r:],b0,.4,rlo,rhi)
                    if e2 is None: break
                    v2=pval(np.r_[m,e2],t.fac,w)
                    if v2>=v-1e-12: break
                    e,v=e2,v2
                if bv is None or v<bv[0]: bv=(v,np.r_[m,e])
            if bv: ok+=1;best.append(bv)
            if time.time()-t0>90: print('   (time limit reached on the grid)');break
        best.sort(key=lambda z:z[0]);pol=[slp(t,x.copy(),w,b0,.4,rlo,rhi)[1] for v,x in best[:25]];mn=min([best[0][0]]+pol);W2.append(min(0,mn,w0))
        print(f'{t.name}: grid {tot} cells, nonempty {ok}; grid min {best[0][0]:.5f} polished {min(pol):.5f}; claimed {w0:.5f}  {time.time()-t0:.0f}s',flush=True)
    dv=f-classmasses(T,W,rlo,rhi);print(f'b0={b0} claimed f {f:.4e}; f with the grid minima {dv+classmasses(T,W2,rlo,rhi):.4e}')
