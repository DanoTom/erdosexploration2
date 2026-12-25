# every finite abelian group of order 2..N, as invariant factors d1 | d2 | ... ; usage: gen_groups.py N
import sys
def parts(n,mx):
    if n==1: yield [];return
    for d in range(min(n,mx),1,-1):
        if n%d==0:
            for p in parts(n//d,d): yield [d]+p
for n in range(2,int(sys.argv[1])+1):
    for p in parts(n,n):
        q=sorted(p)
        if all(q[i+1]%q[i]==0 for i in range(len(q)-1)): print(' '.join(map(str,q)))
