# structure of the worst sum-free sets: best dilates, positions, Fourier
import re,sys,math
from fractions import Fraction as F
def parse(l):
    p=int(l.split()[1]);cl=[int(x) for x in re.findall(r'\((\d+)\)',l.split('D=')[1])];D=sorted({c%p for c in cl}|{(-c)%p for c in cl});return p,D
def T(p,D,a): return F(sum(p-2*min(a*s%p,p-a*s%p) for s in D),p*p)
for l in open(sys.argv[1]):
    if 'D=' not in l: continue
    p,D=parse(l);assert all((x+y)%p not in D for x in D for y in D)
    ts=sorted((T(p,D,a),a) for a in range(1,(p+1)//2));t0,a0=ts[0]
    A=sorted(min(a0*s%p,p-a0*s%p) for s in D)[::2]
    lam=lambda b:sum(math.cos(2*math.pi*b*s/p) for s in D)/p
    lm=min(range(1,p),key=lam)
    # orbit under the stabiliser: which dilates fix D?
    stab=[u for u in range(1,p) if sorted(u*s%p for s in D)==D]
    print(f'p={p:3d} d={len(D)/p:.3f} minT={float(t0):.4f} at a={a0:3d} (2nd {float(ts[1][0]):.4f}, 3rd {float(ts[2][0]):.4f}) |stab|={len(stab)} | rho=-lmin/d={-lam(lm)*p/len(D):.3f} at a={lm} | |a0*D|/p:',' '.join(f'{x/p:.3f}' for x in A))
