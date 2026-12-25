# Independent exact recheck of a set D in Z_p printed by ls3/bb (reads "group p ... D=..." lines on stdin):
# sum-freeness, exact min over characters of T, and the shape of the best dilate.
import re,sys
for l in sys.stdin:
    if 'D=' not in l: continue
    p=int(l.split()[1]); D=set()
    for c in re.findall(r'(-?\d+)', l.split('D=')[1]): D|={int(c)%p,(-int(c))%p}
    D.discard(0); D=sorted(D); S=set(D)
    sf=all((x+y)%p not in S for x in D for y in D)
    v,a=min((sum(p-2*min(a*s%p,p-a*s%p) for s in D),a) for a in range(1,(p+1)//2))
    A=sorted(min(a*s%p,p-a*s%p)/p for s in D)[::2]; small=[x for x in A if x<0.25]; mid=[x for x in A if x>=0.25]
    print(f'p={p:5d} |D|/p={len(D)/p:.4f} sum-free {sf}  exact min T = {v}/{p*p} = {v/p/p:.5f} = 1/18 + {(v/p/p-1/18)*p:.2f}/p | best dilate a={a}: {len(small)} pairs below p/4, the rest in [{min(mid):.3f}, {max(mid):.3f}]')
