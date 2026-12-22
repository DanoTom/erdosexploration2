#!/usr/bin/env python3
"""exactify.py -- turns the floating-point output of cellsearch into an exact rational
certificate (gzip'd JSON lines). NOT trusted: verify_cells.py re-checks everything.

Leaf certificate (integers; see stageB/CERTIFICATE_FORMAT.md):
  s^2/50 - sum_j L_j Q_j = sum c_ab g_a g_b + sum d_m (l_m.w)^2 + (terms with coefficients >= 0)
"""
import sys, gzip, json
from fractions import Fraction as Fr
from math import gcd
from flint import fmpz_mat, fmpq_mat, fmpq

def dec(s):
    n=ord(s[0])-63; bits=[(ord(c)-63)>>(5-i)&1 for c in s[1:] for i in range(6)]; A=[[0]*n for _ in range(n)]; t=0
    for j in range(1,n):
        for i in range(j): A[i][j]=A[j][i]=bits[t]; t+=1
    return A

def fr(q): return Fr(int(q.p),int(q.q))
def lcm(a,b): return a//gcd(a,b)*b

class Ex:
    def __init__(s,g6):
        s.A=dec(g6); s.k=len(s.A); k=s.k; s.mon=[(i,j) for i in range(k) for j in range(i,k)]; s.N=len(s.mon)
        s.pos={m:i for i,m in enumerate(s.mon)}
    # all columns are scaled: Q by 4, to integers
    def quad(s,g,h):
        k=s.k; return [g[i]*h[j]+(g[j]*h[i] if i!=j else 0) for i,j in s.mon]
    def Q4(s,T,p):
        """coefficients of 4*Q(w)"""
        k=s.k; A=s.A; v=[0]*s.N
        if T<0:
            for i,j in s.mon:
                if A[i][j]: v[s.pos[i,j]]+=1
            return v
        for i in range(k):
            if T>>i&1:
                for j in range(i+1,k):
                    if T>>j&1 and A[i][j]: v[s.pos[i,j]]+=4
                if A[p][i]:
                    for j in range(k): v[s.pos[min(i,j),max(i,j)]]+=2-4*(T>>j&1)
        return v
    def small(s,G,c,bas):
        """exact mu>=0, tau<=0 with  tau*sum(w) - c.w = sum mu_a g_a"""
        k=s.k; M=[[0]*k for _ in range(k)]
        for j,b in enumerate(bas):
            for i in range(k): M[i][j]=1 if b<0 else -G[b][i]
        x=fmpz_mat(M).solve(fmpz_mat([[v] for v in c])); x=[fr(x[i,0]) for i in range(k)]
        mu=[]; 
        for b,v in zip(bas,x):
            if b<0:
                if v>0: raise ValueError("tau>0 %s"%v)
            else:
                if v<0: raise ValueError("mu<0 %s"%float(v))
                if v>0 and b>=k: mu.append((b,v))   # coordinates are absorbed
        D=1
        for _,v in mu: D=lcm(D,v.denominator)
        return [D]+[[b,int(v*D)] for b,v in mu]
    def fallback(s,G,rows):
        """Resolve the tight cell with HiGHS and rebuild an exact solution from its support.
        Unknowns: products of cell forms, strategies, squares; rows: monomials (<= s^2/50) and sum L = 1."""
        import numpy as np
        from scipy.optimize import linprog
        k=s.k; N=s.N; cols=[]; tag=[]
        for a in range(len(G)):
            for b in range(max(a,k),len(G)): cols.append(s.quad(G[a],G[b])); tag.append(('c',a,b,0.0))
        for r in rows:
            if r[0]=='s': cols.append(s.Q4(r[1],r[2])); tag.append(r)
            elif r[0]=='q': cols.append(s.quad(r[1],r[1])); tag.append(r)
        A=np.array(cols,float).T; nrm=np.abs(A).max(0); nrm[nrm==0]=1; A=A/nrm
        e=np.array([4/n if t[0]=='s' else 0. for t,n in zip(tag,nrm)])
        rhs=np.array([0.02 if i==j else 0.04 for i,j in s.mon]); rng=np.random.default_rng(1)
        for attempt in range(6):
            cost=rng.random(len(cols))
            r=linprog(cost,A_ub=A,b_ub=rhs,A_eq=e[None,:],b_eq=[1.0],bounds=[(0,None)]*len(cols),method="highs-ds",options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
            if r.status!=0: raise ValueError("fallback LP status %d"%r.status)
            S=[j for j,v in enumerate(r.x) if v>1e-9]; T=[i for i in range(N) if r.slack[i]<1e-10]
            # exact system: tight monomial rows (scaled by 50) and sum of 4*(L/4) = 1
            M=[[50*cols[j][i] for j in S]+[1 if s.mon[i][0]==s.mon[i][1] else 2] for i in T]+[[4 if tag[j][0]=='s' else 0 for j in S]+[1]]
            R,rk=fmpq_mat(fmpz_mat(M)).rref(); n=len(S)
            piv=[next(c for c in range(n+1) if R[i,c]!=0) for i in range(rk)]
            if n in piv or rk!=n: continue
            x=[fr(R[i,n]) for i in range(n)]
            if min(x)<0: continue
            return [(tag[j][0],)+tuple(tag[j][1:]) for j in S]+[('t',None,None,0.0)],x+[Fr(1,50)]
        raise ValueError("fallback: no exact vertex")
    def leaf(s,G,rows,tight,fb=False,D0=10**10):
        """rows: list of parsed basis columns"""
        k=s.k; N=s.N
        def attempt_exact():
            cols=[]
            for r in rows:
                if r[0]=='t': cols.append([1 if i==j else 2 for i,j in s.mon]+[0])
                elif r[0]=='c': cols.append([-x for x in s.quad(G[r[1]],G[r[2]])]+[0])
                elif r[0]=='s': cols.append([-x for x in s.Q4(r[1],r[2])]+[4])
                else: cols.append([-x for x in s.quad(r[1],r[1])]+[0])
            M=fmpz_mat([list(z) for z in zip(*cols)]); b=fmpz_mat([[0]]*N+[[1]])
            x=M.solve(b); return [fr(x[i,0]) for i in range(N+1)]
        if tight:
            if fb: rows,x=s.fallback(G,rows)
            else: x=attempt_exact()
            t=[v for r,v in zip(rows,x) if r[0]=='t'][0]
            if t>Fr(1,50): raise ValueError("t>1/50 by %.3g"%float(t-Fr(1,50)))
            mn=min(v for r,v in zip(rows,x) if r[0]!='t')
            if mn<0: raise ValueError("negative %.3g"%float(mn))
            vals=x   # strategies: coefficient is L/4 -> L=4x
            D=1
            for v in vals: D=lcm(D,v.denominator)
            iv=[int(v*D) for v in vals]
        else:
            D=D0; iv=[max(0,round((r[3] if r[0]!='q' else r[2])*D)) if r[0]!='t' else 0 for r in rows]
            for i,r in enumerate(rows):
                if r[0]=='s': iv[i]=0
            js=[i for i,r in enumerate(rows) if r[0]=='s']
            # L_j/4 with sum L_j = 1 ;  D divisible by 4
            for i in js: iv[i]=max(0,round(rows[i][3]*D/4))
            big=max(js,key=lambda i:iv[i]); iv[big]+=D//4-sum(iv[i] for i in js)
        out={"D":D,"s":[],"c":[],"q":[]}
        for r,v in zip(rows,iv):
            if v==0 or r[0]=='t': continue
            if r[0]=='s':
                if r[1]<0: out["s"].append([r[1],r[2],v])
                else:
                    x=[(r[1]>>i&1) for i in range(k)]; U=r[1]|1<<r[2]; y=[(U>>i&1) for i in range(k)]
                    out["s"].append([r[1],r[2],v,s.small(G,[2*a-1 for a in x],r[4]),s.small(G,[1-2*a for a in y],r[5])])
            elif r[0]=='c':
                if r[1]<k and r[2]<k: continue
                out["c"].append([r[1],r[2],v])
            else: out["q"].append([v]+r[1])
        # self-check of the identity
        res=[(D if i==j else 2*D) for i,j in s.mon]   # D*s^2 ; compare 50*(...)
        acc=[0]*N
        for z in out["s"]:
            for i,v in enumerate(s.Q4(z[0],z[1])): acc[i]+=z[2]*v
        for a,b,v in out["c"]:
            for i,q in enumerate(s.quad(G[a],G[b])): acc[i]+=v*q
        for z in out["q"]:
            for i,q in enumerate(s.quad(z[1:],z[1:])): acc[i]+=z[0]*q
        m=min(r-50*a for r,a in zip(res,acc))
        if m<0: raise ValueError("residual %.3g"%(m/D/50))
        return out

def main():
    fin,fout=sys.argv[1:3]; f=open(fin); hd=f.readline().split(); E=Ex(hd[1]); k=E.k; root=[]; splits={}; bad=0; nfb=0; nl=0; nt=0; mxd=0
    o=gzip.open(fout,"wt",compresslevel=9); lines=f.read().split("\n"); i=0
    while lines[i].startswith("g "): root.append([int(x) for x in lines[i][2:].split(",")]); i+=1
    o.write(json.dumps({"core":hd[1],"root":root},separators=(",",":"))+"\n")
    if len(sys.argv)>3:                             # subtree file: splits of the ancestors come from the top file
        for l in open(sys.argv[3]):
            if l.startswith("S "): _,p,h=l.split(); splits["" if p=="-" else p]=[int(x) for x in h.split(",")]
    def forms(path):
        G=list(root)
        for j in range(len(path)):
            h=splits[path[:j]]; G.append(h if path[j]=="0" else [-x for x in h])
        return G
    while i<len(lines):
        l=lines[i]; i+=1
        if not l: continue
        if l.startswith("S "):
            _,p,h=l.split(); p="" if p=="-" else p; splits[p]=[int(x) for x in h.split(",")]
            o.write(json.dumps({"p":p,"h":splits[p]},separators=(",",":"))+"\n")
        elif l[0] in "LT" and l[1]==" ":
            tag,p=l.split()[:2]; p="" if p=="-" else p; rows=[]
            while lines[i]!="e":
                z=lines[i].split(); i+=1
                if z[0]=='t': rows.append(('t',None,None,float(z[1])))
                elif z[0]=='c': rows.append(('c',int(z[1]),int(z[2]),float(z[3])))
                elif z[0]=='s':
                    r=['s',int(z[1]),int(z[2]),float(z[3])]
                    if r[1]>=0: r+= [[int(x) for x in z[5].split(",")],[int(x) for x in z[7].split(",")]]
                    rows.append(tuple(r))
                else: rows.append(('q',[int(x) for x in z[1].split(",")],float(z[2])))
            i+=1; nl+=1; nt+=tag=="T"
            try:
                c=None; G=forms(p)
                if tag=="L":                     # coarsest rounding that passes the exact self-check
                    for D0 in (4*10**3,4*10**4,4*10**5,4*10**6,10**8,10**10):
                        try: c=E.leaf(G,rows,False,D0=D0); break
                        except ValueError: pass
                else:
                    try: c=E.leaf(G,rows,True)
                    except (ValueError,ZeroDivisionError): pass
                if c is None: nfb+=1; c=E.leaf(G,rows,True,fb=True)
                mxd=max(mxd,len(str(c["D"]))); c["p"]=p; o.write(json.dumps(c,separators=(",",":"))+"\n")
            except (ValueError,ZeroDivisionError) as e:
                bad+=1; 
                if bad<=5: print("  FAIL",tag,p,e)
        elif l.startswith("END"): 
            if "done=1" not in l: print("INCOMPLETE SEARCH"); bad+=1
        else: raise SystemExit("unparsed "+l[:80])
    if not any(l.startswith("END ") for l in lines[-3:]): print("INCOMPLETE SEARCH (no END line)"); bad+=1
    o.close(); print(f"{hd[1]} leaves={nl} tight={nt} fallbacks={nfb} failures={bad} max_digits_D={mxd}")
    return 1 if bad else 0
sys.exit(main())
