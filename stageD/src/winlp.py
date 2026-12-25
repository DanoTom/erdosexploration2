# Corollary E1 plus the window fact, as a linear program over the distribution of |a s| (s in D) at the E1 character a.
# max T(a) = (1/p^2) sum_j c_j (p - 2j)  over c_j in [0,2] (j=1..h), sum c_j = k,
#   window: sum_{j<=w} c_j <= 2*ceil(w/2) for all w,   moment: sum_j c_j cos(2 pi j/p) <= -k^2/(p-k)  (Corollary E1)
# c_j = number of s in D with |a s| = j  for the character a given by E1.
import sys, math, numpy as np
from scipy.optimize import linprog
def lp(p, k, window=True):
    h=(p-1)//2; j=np.arange(1,h+1)
    obj=-(p-2*j)/p**2
    A=[np.cos(2*np.pi*j/p)]; b=[-k*k/(p-k)]
    if window:
        L=np.tril(np.ones((h,h)))
        A+=list(L); b+=[2*math.ceil(w/2) for w in range(1,h+1)]
    r=linprog(obj,A_ub=np.array(A),b_ub=np.array(b),A_eq=[np.ones(h)],b_eq=[k],bounds=[(0,2)]*h,method='highs')
    return -r.fun if r.status==0 else None
for p in map(int,sys.argv[1:]):
    last=None
    for k in range(2,(p+1)//3+1,2):
        v=lp(p,k)
        if v is not None and v>0.08:
            print(f'p={p}: window LP <= 0.08 for all even k < {k}, i.e. d < {k/p:.4f}; at that k: LP {v:.5f}, without window {lp(p,k,False):.5f}')
            break
