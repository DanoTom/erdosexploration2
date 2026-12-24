# Uncoloured method (atoms.py) driven by a proximal bundle method.
# usage: bundleu.py b0 budget out spec [inpool]     spec: N:dir:k+k[,N-1:dir:k+k]   (the first entry gives the models and the PSD blocks)
import sys,os,pickle;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from atoms import *; import ipm
def masterb(D,types,rel=0.0,prox=None,gaptol=0.0):
    m=D['m']
    if 'BL' not in D: D['BL']=ipm.Blocks(D['psd'],m)
    nr=sum(t.nm for t in types);nmu=sum(len(t.pts) for t in types);A=np.zeros((nr+1,m));A[-1]=1;B=np.zeros((nr+1,nmu+2*nr));r=c=0;scl=[];blk=[]
    for t in types:
        sc=np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9);A[r:r+t.nm]=(sp.diags(1/sc)@t.D).toarray();o=len(t.Ph) if t.Ph is not None else 0
        if o!=len(t.pts): t.Ph=np.vstack([t.Ph,t.phi(t.pts[o:])]) if 0<o<len(t.pts) else t.phi(t.pts)
        B[r:r+t.nm,c:c+len(t.pts)]=-t.Ph.T/sc[:,None];blk.append((r,r+t.nm,c,c+len(t.pts)));r+=t.nm;c+=len(t.pts);scl.append(sc)
    k=np.arange(nr);B[k,nmu+k]=1;B[k,nmu+nr+k]=-1;b=np.zeros(nr+1);b[-1]=1;cc=np.zeros(B.shape[1]);cc[nmu:]=1
    R=ipm.solve(D['BL'],A,B,b,cc,tol=1e-7,struct=(blk,nmu,nr),rel=rel,prox=prox,gaptol=gaptol);P=[];o=0;R['nmu']=nmu
    for t,sc in zip(types,scl): P.append(R['lam'][o:o+t.nm]/sc);o+=t.nm
    return R,P
def decideb(D,types,b0,rng,budget,al=.4,rhi=.4,seeds=250,per=120,cap=900,rounds=500,log=sys.stdout,save=None,t0=1e-3,center=None,its={1:1500,2:1500,3:4000,4:15000}):
    T0=time.time();best=(None,-1e9);ub=None;tt=t0;lc,fc=center if center is not None else (None,None);gt=1e-5;rlo=8*b0
    for t in types:
        ok=t.b>=b0-1e-12;t.pts,t.b=t.pts[ok],t.b[ok]
        if len(t.pts)<seeds: addpts(t,*seedpts(t,b0,rng,seeds-len(t.pts),al,rlo,rhi))
        if len(t.pts)>cap: q=np.sort(rng.choice(len(t.pts),cap,replace=False));t.pts,t.b=t.pts[q],t.b[q]
        t.Ph=None
    print('   seeds',[len(t.pts) for t in types],f'{time.time()-T0:.0f}s',file=log,flush=True)
    for it in range(rounds):
        a=time.time();R,P=masterb(D,types,rel=.02) if lc is None else masterb(D,types,prox=(tt,lc),gaptol=gt);dv=R['dobj'];lam=R['lam'][:-1];t1=time.time();W=[];new=0;o=0
        for t,p in zip(types,P):
            L=len(t.pts);mu=R['u'][o:o+L];o+=L;w=p[t.ids]*t.cf;pv=t.Ph@p;S=np.unique(np.r_[np.argsort(-mu)[:per//3],np.argsort(pv)[:per//3],rng.choice(L,min(L,per//3))])
            Y,B,V=pricemany(t.pts[S],t.n,t.pp,t.F,al,rlo,rhi,t.fac,w,b0,its[t.k],int(rng.integers(1<<30)));W.append(min(0.0,V.min()));g=V<-1e-9;new+=int(g.sum())
            if L>cap: keep=np.zeros(L,bool);keep[np.argsort(pv)[:cap*2//3]]=True;keep[np.argsort(-mu)[:cap//2]]=True;t.pts,t.b,t.Ph=t.pts[keep],t.b[keep],t.Ph[keep]
            t.pts=np.vstack([t.pts,Y[g]]);t.b=np.r_[t.b,B[g]]
        f=dv+mass(types,W);kind='-'
        if lc is None: lc,fc=lam,f;kind='S'
        else:
            pred=dv-fc
            if f>=fc+.1*pred: kind='S';tt=tt/2 if f>=fc+.5*pred else tt;lc,fc=lam,f
            else: tt=min(tt*1.25,1e3) if f<fc-5*pred else tt
            if ub is not None and dv-fc<.15*(ub-fc) and it%2: tt/=2        # steps too short compared with the known gap
        gt=max(1e-8,min(1e-3,.02*max(dv-fc,1e-7)))
        if f>best[1]: best=(P,f)
        print(f'   b0 {b0:.5f} it {it} model {dv:.3e} f {f:.2e} best {best[1]:.2e} {kind} t {tt:.1e} slack {R["u"][R["nmu"]:].sum():.2e} {R["status"]}/{R["it"]} pts {[len(t.pts) for t in types]} new {new} master {t1-a:.1f}s price {time.time()-t1:.1f}s T {time.time()-T0:.0f}',file=log,flush=True)
        if save and it%5==4: pickle.dump(dict(b0=b0,pts=[(t.pts,t.b) for t in types],y=R['y'],best=best,center=(lc,fc),t=tt),open(save,'wb'))
        if best[1]>0: return False,R,best
        if it%5==4:
            R0,_=masterb(D,types,rel=.02);ub=R0['obj'];print(f'      primal value {R0["obj"]:.3e}',file=log,flush=True)
            if ub<1e-5: return True,R0,best
        if time.time()-T0>budget: break
    return None,R,best
def loadspec(spec):
    out=[]
    for i,s in enumerate(spec.split(',')):
        N,d,ks=s.split(':');Di,T=load(int(N),d,[int(k) for k in ks.split('+')])
        if i==0: D=Di;N0=int(N);d0=d
        else: T=lift(T,d0,N0,D['m'])
        out=T+out if i else T
    return D,out
if __name__=='__main__':
    b0,bud,out=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3];D,T=loadspec(sys.argv[4]);rng=np.random.default_rng(int(b0*1e6));print('models',D['m'],'types',[(t.k,t.nm) for t in T],flush=True)
    if os.environ.get('LIN')=='1': linear_only(T)
    if len(sys.argv)>5:
        for t,(X,b) in zip(T,pickle.load(open(sys.argv[5],'rb'))['pts']): t.pts,t.b=X,b
    c=None;t0=1e-3
    if os.environ.get('RESUME')=='1':
        q=pickle.load(open(sys.argv[5],'rb'))
        if q['b0']==b0: c=q.get('center')   # a centre keeps its value only for the same b0
    r,R,best=decideb(D,T,b0,rng,bud,save=out,center=c,cap=int(os.environ.get('CAP','900')),per=int(os.environ.get('PER','120')));pickle.dump(dict(b0=b0,res=r,pts=[(t.pts,t.b) for t in T],y=R['y'],best=best),open(out+'.end','wb'));print(f'BUN {sys.argv[4]} b0={b0:.5f} feasible={r} f={best[1]:.3e}',flush=True)
