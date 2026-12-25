# for a set D: exact min T, and min over chi of best trig majorant of 1-|phi|/pi with harmonics in K  (LP over a grid of angles, worst case given the lambda's)
import numpy as np,itertools,sys
from scipy.optimize import linprog
def lam(md,D):
    ch=list(itertools.product(*map(range,md)));return ch,{c:sum(np.cos(2*np.pi*sum(a*x/m for a,x,m in zip(c,s,md))) for s in D) for c in ch}
def T(md,D,c): 
    t=0
    for s in D: q=sum(a*x/m for a,x,m in zip(c,s,md))%1;t+=1-2*min(q,1-q)
    return t
phi=np.linspace(0,np.pi,721)
def major(d,vals,K):  # max of int (1-phi/pi) dmu, mu>=0 mass d with cos-moments vals (tolerance 1e-9): dual of the majorant
    A=np.vstack([np.ones_like(phi)]+[np.cos(k*phi) for k in K]);r=linprog(-(1-phi/np.pi),A_ub=np.vstack([A,-A]),b_ub=np.r_[np.r_[d,vals]+1e-5,-np.r_[d,vals]+1e-5],bounds=(0,None),method='highs');return -r.fun if r.status==0 else np.nan
def sym(md,D): return sorted({tuple(s) for s in D}|{tuple(-x%m for x,m in zip(s,md)) for s in D})
def power(p,e): g=next(g for g in range(2,p) if len({pow(g,i,p) for i in range(p-1)})==p-1);return [(pow(g,e*i,p),) for i in range((p-1)//e)]
S={'C5':((5,),[(2,)]),'C13 cubes':((13,),power(13,3)),'Z41 quartic':((41,),power(41,4)),'Z101 quintic':((101,),power(101,5)),'Z71 quintic':((71,),power(71,5)),'Clebsch':((2,2,2,2),[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,1,1)]),'Z29':((29,),[(1,),(3,),(7,),(12,)]),'Z21':((21,),[(1,),(3,),(8,)]),'Z28':((28,),[(1,),(3,),(7,),(12,)]),'Z40':((40,),[(1,),(3,),(7,),(11,),(16,),(20,)]),'Z4^2':((4,4),[(1,0),(0,1),(2,2)]),'Z19':((19,),[(1,),(3,),(7,)])}
if __name__=='__main__':
    for nm,(md,D) in S.items():
        D=sym(md,D);n=int(np.prod(md));d=len(D)/n;ch,L=lam(md,D);best=[9]*5;arg=None
        for c in ch:
            if not any(c): continue
            t=T(md,D,c)/n
            if t<best[0]-1e-12: best[0]=t;arg=c
        order=sorted((c for c in ch if any(c)),key=lambda c:T(md,D,c))[:12]
        for c in order:
            v=[L[tuple(k*x%m for x,m in zip(c,md))]/n for k in (1,2,3,4)]
            for j,K in enumerate([(1,),(1,2),(1,2,3),(1,3)]): best[j+1]=min(best[j+1],major(d,[v[k-1] for k in K],K))
        lm=min(L[c] for c in ch if any(c))/n
        print(f'{nm:13s} n={n:4d} d={d:.4f} -lmin/d={-lm/d:.4f} | T {best[0]:.5f} | harmonics 1: {best[1]:.5f}  1,2: {best[2]:.5f}  1,2,3: {best[3]:.5f}  1,3: {best[4]:.5f}')
