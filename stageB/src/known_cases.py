"""known_cases.py -- auxiliary, not part of the proof: for each of the 41 cores, the fractional chromatic number (floating-point LP,
rounded), whether it maps to the Clebsch graph, and whether it is an Andrasfai graph. Needs numpy and scipy."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from enumerate_cores import *
import numpy as np
from scipy.optimize import linprog
from fractions import Fraction
res=cores(13)
cl=[sum(1<<(x^g) for g in (1,2,4,8,15)) for x in range(16)]
def hom(A,B): # homomorphism A->B exists?
    n=len(A); order=[0]; 
    while len(order)<n: order.append(max((v for v in range(n) if v not in order),key=lambda v:sum(A[v]>>u&1 for u in order)))
    img={}
    def go(i):
        if i==n: return True
        v=order[i]; c=(1<<len(B))-1
        for u in order[:i]:
            if A[v]>>u&1: c&=B[img[u]]
        if i==0: c=1   # vertex-transitive target
        while c:
            w=(c&-c).bit_length()-1; c&=c-1; img[v]=w
            if go(i+1): return True
        img.pop(v,None); return False
    return go(0)
def andrasfai(d): n=3*d-1; return [sum(1<<((v+j)%n) for j in range(d,2*d)) for v in range(n)]
out=[]
for n in range(5,14):
    for g in res[n]:
        A=from_g6(g); ind=[I for I in range(1,1<<n) if all(not(I>>v&1 and A[v]&I) for v in range(n))]
        mx=[I for I in ind if all(I>>v&1 or A[v]&I for v in range(n))]
        M=-np.array([[I>>v&1 for I in mx] for v in range(n)],float); r=linprog([1]*len(mx),A_ub=M,b_ub=-np.ones(n),method='highs')
        name=''
        for d in range(2,6):
            if 3*d-1==n and isomorphic(A,invariant(A)[1],andrasfai(d),invariant(andrasfai(d))[1]): name=f'Andrasfai {d}'
        out.append((n,g,Fraction(r.fun).limit_denominator(60),hom(A,cl),name))
for o in out: print(o[0],o[1],'chi_f=',o[2],'->Clebsch' if o[3] else '',o[4])
print('to Clebsch:',sum(o[3] for o in out))
