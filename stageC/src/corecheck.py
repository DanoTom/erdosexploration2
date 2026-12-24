# compiled kernel (finecore) against the plain Python version (fine.FType.maps/emin, HiGHS, full enumeration of faces).  usage: corecheck.py 0..3   (needs a5)
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fine import *
from check_fine import tests
import finecore as fc
from collections import Counter
N,d=5,'a5';D,T=loadf(N,d);b0=.022;rlo,rhi=8*b0,.4;rng=np.random.default_rng(1)
which=int(sys.argv[1]);t0,cls,refs,nm=tests(T)[which];t=FType(t0,cls,refs,N,d,1.,nm);Z=t.rmu(rng,150);buf=np.zeros((3**t.nf,t.nf+2));C=Counter();shown=0
for z in Z:
    c=rng.normal(size=t.dim);y=t.emin(z,c,b0,rlo,rhi);ok,x=fc.emin(z,c,t.T,b0,rlo,rhi,-1.,60,buf);C[(y is not None,ok)]+=1
    M,E,JM,JE=t.maps(z);M2,E2,J2,K2=fc.maps(z,t.T)
    d1,d2,d3=abs(E-E2).max(),abs(JE-K2).max(),abs(JM-J2).max()
    if ok:
        Mx,Ex,_,_=t.maps(x);no=fc.halves(Mx,Ex,t.nf,1e9,buf);h=buf[:no,0].min();q=qpmin(Mx,Ex,t.nf,.5,-1.);C['half differs']+=abs(h-q)>1e-9
        if abs(h-q)>1e-9 and shown<2: shown+=1;print('half',h,q,'M',Mx,'z',np.round(x,5))
    C['jac differs']+=max(d2,d3)>1e-6
    if ok and y is None:
        A,b=t.cons(x,rlo,rhi,b0);C['compiled point ok']+=(b>=-1e-8).all() and qpmin(t.maps(x)[0],t.maps(x)[1],t.nf,.5,-1.)>=b0-1e-9
    if max(d1,d2,d3)>1e-6 and shown<2: shown+=1;print('jac',d1,d2,d3,'a sums',[sum(z[d] for d in ds) for ds in t.rc.values()])
print(nm,dict(C))
