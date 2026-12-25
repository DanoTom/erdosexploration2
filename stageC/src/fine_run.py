# Joint feasibility with degree-refined types (fine.py), proximal bundle method as in classes.decideq but with the compiled pricing.
# usage: fine_run.py spec b0 budget out [pool specname_of_pool]    env: MIND=1 adds "every degree >= 4 b0" (Lemma K), RLO/RHI restrict the edge density
from fine import *
bits=lambda p:bin(p).count('1');o3=classes.orb
TY=dict(v=(1,[0],classes.ident,1.0),edge=(2,[2,1],classes.ident,'e'),nonedge=(2,[0,0],classes.ident,'n'),P3=(3,[4,4,3],o3((4,4,3)),.16),I3=(3,[0,0,0],bits,1.0),M2=(4,[8,4,2,1],classes.coarse2k2,.16))
TY['3K1']=TY['I3'];TY['2K2/3']=TY['M2']
R0=dict(v=[],edge=[],nonedge=[],P3=[],I3=[],M2=[])
FS={'base':{},'n':dict(nonedge=[(0,3),(1,2),(2,1)]),'en':dict(nonedge=[(0,3),(1,2),(2,1)],edge=[(0,1),(0,2)]),'enA':dict(nonedge=[(0,3),(1,2),(2,1)],edge=[(0,1),(0,2),(1,2),(2,1)],v=[(0,1),(0,0),(1,0)]),
 'all':dict(nonedge=[(0,3),(1,2),(2,1)],edge=[(0,1),(0,2),(1,2),(2,1)],v=[(0,1),(0,0),(1,0)],P3=[(0,3),(0,1)],I3=[(0,1),(0,2)],M2=[(0,1),(0,2)])}
def buildf(spec,N,d,only=None):
    D,T=loadf(N,d);out=[]
    for nm,refs in {**R0,**FS[spec]}.items():
        if only and nm not in only: continue
        k,adj,cls,mass=TY[nm];t0=[t for t in T if t.k==k and list(t.adj)==adj]
        if t0: out.append(FType(t0[0],cls,refs,N,d,mass,nm))
    return D,out
def carry(t,o,X):
    """points of the type o (same classes, other refinements) as starting guesses for t"""
    Z=np.zeros((len(X),t.dim));v=lambda a,c:X[:,o.V[min((a,c),(c,a))]];m=np.maximum(X[:,:t.r],1e-9)
    for p,i in t.V.items():
        if p in o.V: Z[:,i]=X[:,o.V[p]]
        elif len(p)==3: Z[:,i]=v(p[0],p[1])*v(p[1],p[2])/m[:,p[1]]
        else: Z[:,i]=v(p[0],p[1])*v(p[1],p[2])*v(p[2],p[3])/m[:,p[1]]/m[:,p[2]]
    return Z
def price(t,p,b0,rng,rlo,rhi,mu,pv,per,its,fresh):
    w=p[t.ids];L=len(t.pts);S=np.unique(np.r_[np.argsort(-mu)[:per],np.argsort(pv)[:per],rng.integers(L,size=per//2)]);Y,V=t.improve(t.pts[S],w,b0,rng,rlo,rhi,its);Y2,V2=t.fresh(b0,rng,fresh,rlo,rhi,w,its);return np.vstack([Y,Y2]),np.r_[V,V2]
CV={}
def decide(D,types,b0,rng,budget,rhi=.4,per=40,save=None,t0=1e-3,cap=25000,log=sys.stdout,center=None):
    T0=time.time();best=(None,-1e9,None);ub=None;tt=t0;lc=center;fc_=None;gt=1e-5;rlo=max(8*b0,float(os.environ.get('RLO','0')));rhi=min(rhi,float(os.environ.get('RHI','1')))
    for t in types:
        X=t.fresh(b0,rng,int(os.environ.get('SEED','1500')),rlo,rhi)[0];t.pts=np.vstack([t.pts,X]);t.Ph=None
        if not len(t.pts): print('   ',t.name,'no point of K found',file=log,flush=True);return False,None,best
    print('   seeds',[len(t.pts) for t in types],f'{time.time()-T0:.0f}s',file=log,flush=True)
    def unpack(lam):
        P=[];o=0
        for t in types: sc=np.maximum(np.abs(t.D).max(axis=1).toarray().ravel(),1e-9);P.append(lam[o:o+t.nm]/sc);o+=t.nm
        return P
    def evaluate(lam,eff=3):
        """f at a dual point given by its row multipliers: the free multiplier of sum y = 1 is recovered from an exact small problem"""
        P=unpack(lam);W=[]
        for t,p in zip(types,P):
            t.Ph=t.phi(t.pts);pv=t.Ph@p;Y,V=price(t,p,b0,rng,rlo,rhi,-pv,pv,per*eff,10,per*eff);W.append(min(0.,V.min(),pv.min()));t.pts=np.vstack([t.pts,Y[V<-1e-10]])
        return classmasses(types,W,rlo,rhi),W
    if lc is not None:
        c0,W=evaluate(lc);print(f'   centre: pricing part {c0:.3e} W {np.round(W,5)}',file=log,flush=True);fc_=center_value+c0 if (center_value:=CV.get('v')) is not None else None
        if fc_ is None: lc=None
        else: print(f'   centre: f {fc_:.3e}',file=log,flush=True)
    for it in range(2000):
        a=time.time();R,P=masterq(D,types,rel=.02) if lc is None else masterq(D,types,prox=(tt,lc),gaptol=gt);dv=R['dobj'];lam=R['lam'][:-1];t1=time.time();W=[];new=0;o=0
        for t,p in zip(types,P):
            L=len(t.pts);mu=R['u'][o:o+L];o+=L;pv=t.Ph@p;Y,V=price(t,p,b0,rng,rlo,rhi,mu,pv,per,8,3*per);W.append(min(0.,V.min()));g=V<-1e-10;new+=int(g.sum())
            if L>cap: keep=np.zeros(L,bool);keep[np.argsort(pv)[:cap*2//3]]=True;keep[np.argsort(-mu)[:cap//2]]=True;t.pts,t.Ph=t.pts[keep],t.Ph[keep]
            t.pts=np.vstack([t.pts,Y[g]])
        f=dv+classmasses(types,W,rlo,rhi);kind='-'
        if lc is None: lc,fc_=lam,f;kind='S';CV['cd']=dv
        else:
            pred=dv-fc_
            if f>=fc_+.1*pred: kind='S';tt=tt/2 if f>=fc_+.5*pred else tt;lc,fc_=lam,f;CV['cd']=dv
            else:
                tt=min(tt*1.25,1e3) if f<fc_-5*pred else tt
                if ub is not None and pred<.15*(ub-fc_) and it%2: tt/=2
        gt=max(1e-8,min(1e-3,.02*max(dv-fc_,1e-7)))
        if f>best[1] and f>0:
            W2=[]
            for i,(t,p) in enumerate(zip(types,P)): pv=t.Ph@p if len(t.Ph)==len(t.pts) else t.phi(t.pts)@p;Y,V=price(t,p,b0,rng,rlo,rhi,-pv,pv,400,15,1500);W2.append(min(W[i],V.min()));q=np.argsort(V)[:300];q=q[V[q]<-1e-10];t.pts=np.vstack([t.pts,Y[q]])
            f2=dv+classmasses(types,W2,rlo,rhi);print(f'      heavy check: f {f:.3e} -> {f2:.3e} W {np.round(W2,5)}',file=log,flush=True);f=f2;W=W2
            if kind=='S': fc_=f2
        if f>best[1]: best=(P,f,W)
        print(f'   b0 {b0:.5f} it {it} model {dv:.3e} f {f:.2e} best {best[1]:.2e} {kind} t {tt:.1e} W {np.round(W,4)} {R["status"]}/{R["it"]} pts {[len(t.pts) for t in types]} new {new} master {t1-a:.1f}s price {time.time()-t1:.1f}s T {time.time()-T0:.0f}',file=log,flush=True)
        if save and it%5==4: pickle.dump(dict(b0=b0,pts=[t.pts for t in types],y=R['y'],best=best,center=(lc,fc_),cdual=CV.get('cd'),t=tt),open(save,'wb'))
        if best[1]>float(os.environ.get('FMIN','0')): return False,R,best     # FMIN: margin asked for before calling it an exclusion
        if it%5==4:
            R1,_=masterq(D,types,rel=.02);ub=R1['obj'];print(f'      primal value {ub:.3e}',file=log,flush=True)
            if ub<1e-5: return True,R1,best
            P1=unpack(R1['lam'][:-1]);o=0;W1=[]
            for t,p in zip(types,P1): L=len(t.pts);mu=R1['u'][o:o+L];o+=L;pv=t.phi(t.pts)@p;Y,V=price(t,p,b0,rng,rlo,rhi,mu,pv,per,8,3*per);W1.append(min(0.,V.min()));t.pts=np.vstack([t.pts,Y[V<-1e-10]])
            print(f'      at the plain dual: f {R1["dobj"]+classmasses(types,W1,rlo,rhi):.2e} W {np.round(W1,4)}',file=log,flush=True)
        if time.time()-T0>budget: break
    return None,R,best
if __name__=='__main__':
    sp_,b0,bud,out=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4];N,d=int(os.environ.get('N','8')),os.environ.get('DIR','b8');only=os.environ.get('ONLY');D,T=buildf(sp_,N,d,only.split(',') if only else None);rng=np.random.default_rng(int(b0*1e6))
    print('models',D['m'],'min degree' if MIND else '',[(t.name,t.refs,'labels',t.nf,'dim',t.dim,'monos',t.nm) for t in T],flush=True)
    if len(sys.argv)>6 and sys.argv[6] in FS:                  # pool made by this program: spec name of that run
        q=pickle.load(open(sys.argv[5],'rb'));_,O=buildf(sys.argv[6],N,d,only.split(',') if only else None);wm=int(os.environ.get('WARM','3000'))
        for t,o,X in zip(T,O,q['pts']):
            X=X[rng.permutation(len(X))[:wm]]
            if o.vars==t.vars and q['b0']>=b0: t.pts=X          # same type, K only grows: keep the points exactly
            else: t.pts=t.improve(carry(t,o,X),np.zeros(len(t.fac)),b0,rng,8*b0,.4,0)[0]     # only the masses are kept
    elif len(sys.argv)>6:
        q=pickle.load(open(sys.argv[5],'rb'));rlo=8*b0
        for (_,nm,*_),(X,b) in zip([e for part in SPECS[sys.argv[6]] for e in part[2]],q['pts']):
            for t in T:
                if t.name=={'3K1':'I3','2K2/3':'M2'}.get(nm,nm): X=X[rng.permutation(len(X))[:int(os.environ.get('WARM','3000'))]];t.pts=t.improve(t.extend(X,t.base),np.zeros(len(t.fac)),b0,rng,rlo,.4,0)[0]
    ce=None
    if os.environ.get('CENTER'): q=pickle.load(open(os.environ['CENTER'],'rb'));ce=q['center'][0];CV['v']=q['cdual']
    r,R,best=decide(D,T,b0,rng,bud,save=out,center=ce,t0=float(os.environ.get('T0','1e-3')),per=int(os.environ.get('PER','100')),cap=int(os.environ.get('CAP','25000')));pickle.dump(dict(b0=b0,res=r,spec=sp_,mind=MIND,pts=[t.pts for t in T],y=R['y'] if R else None,best=best,center=None,cdual=CV.get('cd')),open(out+'.end','wb'));print(f'FINE {sp_} N={N} b0={b0:.5f} feasible={r} f={best[1]:.3e}',flush=True)
