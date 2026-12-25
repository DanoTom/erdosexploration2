# threshold: largest t for which a pseudo-law survives (bisection), active-set majorants
import sys;from sdp import *
def threshold(m,base,maj,d,lo=.07,hi=.12,steps=6,maxtime=30,act=None,log=None,extra=None):
    act=act or list(dict.fromkeys(int(np.argmin([c[0]*d-c[1]*r*d+c[2]*(2*r*r-1)*d+c[3]*(-4*r**3+3*r)*d for c in maj])) for r in (.4,.5,.6,.7,.8,.9)))
    z=None
    for _ in range(steps):
        t=(lo+hi)/2
        for it in range(8):
            m.psd=list(base);localize(m,d,t,[maj[i] for i in act]);
            if extra: extra(m,d,t)
            st,dl,dual,z1,y,tm=m.solve([(dens(m)[None,:m.off[-1]],d)],maxtime=maxtime,tol=1e-7)
            if dl is None or dl>0: break
            m.psd=list(base);localize(m,d,t,maj);e=m.eig(z1);viol=sorted((v,int(k[1:])) for k,v in e.items() if k[0]=='T' and int(k[1:]) not in act)
            if viol[0][0]>-1e-6: break
            act+=[i for v,i in viol[:4] if v<-1e-6]
        if log: log(f'   d {d} t {t:.4f} {st} delta {dl:.2e} act {len(act)} {tm:.0f}s')
        if dl is not None and dl>0: hi=t
        else: lo=t;z=z1
    return lo,hi,z,act
if __name__=='__main__':
    kind,ext=sys.argv[1],int(sys.argv[2]);t0=time.time();maj=majorants();m=build(kind,ext);base=list(m.psd)
    for d in map(float,sys.argv[3:]):
        lo,hi,z,act=threshold(m,base,maj,d);print(f'{kind}{ext} d={d:.3f}: survives up to T in [{lo:.4f},{hi:.4f}]  ({time.time()-t0:.0f}s)',flush=True)
