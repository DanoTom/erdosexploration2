"""hi.py out < binary : LP helper of vegalift. min t : t*S + sum x_j v_j = 0 (N rows), sum of candidate weights = 1. Writes t and the dual vector."""
import sys, numpy as np
from scipy.optimize import linprog
b=sys.stdin.buffer.read(); R,n,ns=np.frombuffer(b[:24],np.int64); D=np.frombuffer(b[24:],float).reshape(n,R)
from scipy.sparse import csc_matrix
c=np.zeros(n); c[0]=1; rhs=np.zeros(R); rhs[-1]=1; bd=[(None,None)]+[(0,None)]*(n-1); ans=None
for m in ("highs-ds","highs-ipm","highs"):
    r=linprog(c,A_eq=csc_matrix(D.T),b_eq=rhs,bounds=bd,method=m,options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10,time_limit=60))
    if r.status==0: ans=r; break
np.array([1. if ans else 0.,ans.fun if ans else 0.]+(list(ans.eqlin.marginals) if ans else [0.]*R)).tofile(sys.argv[1])
