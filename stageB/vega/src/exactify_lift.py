#!/usr/bin/env python3
"""exactify_lift.py lift.txt cells.txt path raw.out.xz out.jsonl.xz -- turns the floating-point output of vegalift into
exact integers. NOT trusted: ../verify_vega.py checks everything again, from its own definitions."""
import sys, lzma, json
from fractions import Fraction as Fr
from math import gcd
from flint import fmpz_mat, fmpq_mat
fr=lambda q: Fr(int(q.p),int(q.q))
def lcm(a,b): return a//gcd(a,b)*b
class Ex:
    def __init__(s,model):
        L=[[int(x) for x in l.split()] for l in open(model)]; k,kb,m,nf,nq=L[0]; s.k,s.kb,s.m=k,kb,m; i=1; s.F=L[i:i+kb]; i+=kb; s.P=[tuple(x) for x in L[i:i+m]]; i+=m; s.root=L[i:i+nf]; i+=nf; s.H=L[i:i+nq]
        s.mon=[(a,b) for a in range(k) for b in range(a,k)]; s.N=len(s.mon); s.pos={}
        for t,(a,b) in enumerate(s.mon): s.pos[a,b]=s.pos[b,a]=t
        s.pid={}
        for q,(a,b) in enumerate(s.P): s.pid[a,b]=s.pid[b,a]=q
        s.sq=[(1 if a==b else 2) if b<kb else 0 for a,b in s.mon]
    def ev(s,q): return s.pos[s.P[q][0],s.kb+2*q]
    def quad(s,g,h): return [g[a]*h[b]+(g[b]*h[a] if a!=b else 0) for a,b in s.mon]
    def strat(s,T,p):
        """200*Q"""
        v=[0]*s.N; k=s.kb
        if T<0:
            for a in range(k):
                for b in range(a): v[s.pos[a,b]]+=50*s.F[a][b]
            for q in range(s.m): v[s.ev(q)]+=50
            return v
        In=[T>>i&1 for i in range(k)]
        for a in range(k):
            for b in range(a):
                if In[a] and In[b] and s.F[a][b]: v[s.pos[a,b]]+=200
        def rem(u):
            for j in range(k): v[s.pos[u,j]]+=100*(1-2*In[j])
        for u in range(k):
            if In[u] and s.F[p][u]: rem(u)
        for q,(a,b) in enumerate(s.P):
            if In[a] and In[b]: v[s.ev(q)]+=200
            if a==p and In[b]: rem(s.kb+2*q)
            if b==p and In[a]: rem(s.kb+2*q+1)
        return v
    def order(s,O,o):
        """200*(s^2/50 + (1/5)(w(S)(3s/10-w(O)) - I))"""
        k=s.kb; v=[4*x for x in s.sq]; m=len(o)
        for i in o:
            for j in range(k): v[s.pos[i,j]]+=12-(40 if O>>j&1 else 0)
        def A(i,j):
            q=s.pid.get((i,j)); return (2+q if s.P[q][0]==i else 1) if q is not None else s.F[i][j]
        for i in range(m):
            p=o[i]; v[s.pos[p,p]]-=20
            for d in range(1,m):
                j=o[(i+d)%m]; st=False; part=-1
                for e in range(d):
                    a=A(o[(i+e)%m],j)
                    if a==1 or (a>=2 and e): st=True; break
                    if a>=2: part=a-2
                if st: break
                v[s.pos[p,j]]-=40
                if part>=0: v[s.ev(part)]+=40; break
        return v
    def small(s,G,c,bas):
        """multipliers proving -c.w >= 0 on the cell"""
        k=s.k; M=[[1 if b<0 else -G[b][i] for b in bas] for i in range(k)]
        x=fmpz_mat(M).solve(fmpz_mat([[v] for v in c])); mu=[]
        for b,v in zip(bas,(fr(x[i,0]) for i in range(k))):
            if b<0:
                if v>0: raise ValueError("tau>0 %.3g"%float(v))
            elif v<0: raise ValueError("mu<0 %.3g"%float(v))
            elif v>0 and b>=k: mu.append((b,v))
        D=1
        for _,v in mu: D=lcm(D,v.denominator)
        return [D]+[[b,int(v*D)] for b,v in mu]
    def col(s,G,r):
        """integer column with 200*identity scaling: returns coefficients of  200*Q (strategies) or 50*C"""
        t=r[0]
        if t=='s': return s.strat(r[1],r[2])
        if t=='o': return s.order(r[1],r[2])
        if t=='c': return [50*x for x in s.quad(G[r[1]],G[r[2]])]
        if t=='q': return [50*x for x in s.quad(r[1],r[1])]
        if t=='h': return [50*x for x in s.H[r[1]]]
    def solve_fb(s,G,rows):
        import numpy as np
        from scipy.optimize import linprog
        tag=[('c',a,b) for a in range(len(G)) for b in range(max(a,s.k),len(G))]+[('h',i) for i in range(len(s.H))]
        seen=set()
        for r in rows:
            if r[0] in 'soq' and repr(r[:3]) not in seen: seen.add(repr(r[:3])); tag.append(r)
        cols=[s.col(G,r) for r in tag]; fn=[sum(v*v for v in g)**.5 for g in G]    # scale every form to norm 1
        nrm=np.array([50*fn[r[1]]*fn[r[2]] if r[0]=='c' else 50.*sum(v*v for v in r[1]) if r[0]=='q' else 50. if r[0]=='h' else 200. for r in tag]); A=np.array(cols,float).T/nrm
        e=np.array([1. if t[0] in 'so' else 0. for t in tag]); rhs=np.array(s.sq,float)/50
        for att in range(8):
            rng=np.random.default_rng(att//2)
            r=linprog(rng.random(len(cols)),A_ub=A,b_ub=rhs,A_eq=e[None,:],b_eq=[1.0],bounds=(0,None),method="highs-ds",options=dict(primal_feasibility_tolerance=[1e-10,1e-9][att%2],dual_feasibility_tolerance=1e-9,time_limit=60))
            if r.status==4 or r.status==1: continue
            if r.status!=0: raise ValueError("fallback LP status %d"%r.status)
            S=[j for j,v in enumerate(r.x) if v>1e-9]; T=[i for i in range(s.N) if r.slack[i]<1e-10]
            M=[[cols[j][i] for j in S]+[s.sq[i]] for i in T]+[[4 if tag[j][0] in 'so' else 0 for j in S]+[1]]
            R,rk=fmpq_mat(fmpz_mat(M)).rref(); n=len(S); piv=[next(c for c in range(n+1) if R[i,c]!=0) for i in range(rk)]
            if n in piv or rk!=n: continue
            x=[fr(R[i,n]) for i in range(n)]
            if min(x)<0: continue
            return [tag[j] for j in S],x
        raise ValueError("fallback: no exact vertex")
    def empty(s,G):
        """m >= 0 with sum m_a g_a negative in every coordinate"""
        import numpy as np
        from scipy.optimize import linprog
        A=np.array(G[s.k:],float).T; n=np.abs(A).max(0); r=linprog(np.ones(A.shape[1]),A_ub=A/n,b_ub=-np.ones(s.k),bounds=[(0,None)]*A.shape[1],method="highs")
        if r.status: raise ValueError("not empty? status %d"%r.status)
        for D in (1,8,64,1000,10**5,10**8):
            m=[round(D*x/y) for x,y in zip(r.x,n)]
            if all(sum(a*g[i] for a,g in zip(m,G[s.k:]) if a)<0 for i in range(s.k)): return [[s.k+j,a] for j,a in enumerate(m) if a]
        raise ValueError("rounding of the emptiness proof")
    def exact(s,G,rows):
        cols=[]
        for r in rows:
            if r[0]=='t': cols.append([-x for x in s.sq]+[0])
            else: cols.append(s.col(G,r)+[4 if r[0] in 'so' else 0])
        for q in range(s.N+1-len(cols)): raise ValueError("basis size")
        x=fmpz_mat([list(z) for z in zip(*cols)]).solve(fmpz_mat([[0]]*s.N+[[1]])); x=[fr(x[i,0]) for i in range(s.N+1)]
        t=[v for r,v in zip(rows,x) if r[0]=='t'][0]        # here t is 50*t
        if t>1: raise ValueError("t>1/50 by %.3g"%float(t/50-Fr(1,50)))
        if min(v for r,v in zip(rows,x) if r[0]!='t')<0: raise ValueError("negative")
        return rows,x
    def leaf(s,G,rows,mode,D0=0):
        if mode=='round':
            D=D0; iv=[]
            for r in rows:
                x=r[-1] if r[0]!='t' else 0
                if r[0] in 'so': x/=4
                iv.append(max(0,round(x*D)))
            js=[i for i,r in enumerate(rows) if r[0] in 'so']; big=max(js,key=lambda i:iv[i]); iv[big]+=D//4-sum(iv[i] for i in js)
            if iv[big]<0: raise ValueError("rounding")
        else:
            rows,x=(s.exact if mode=='exact' else s.solve_fb)(G,rows); D=1
            for v in x: D=lcm(D,v.denominator)
            iv=[int(v*D) for v in x]
        acc=[0]*s.N; out={"D":D,"s":[],"o":[],"h":[],"c":[],"q":[]}; cached={}
        for r,v in zip(rows,iv):
            if v==0 or r[0]=='t': continue
            for i,x in enumerate(s.col(G,r)):
                if x: acc[i]+=v*x
        if any(D*x-a<0 for x,a in zip(s.sq,acc)): raise ValueError("residual")
        for r,v in zip(rows,iv):
            if v==0 or r[0] =='t': continue
            if r[0]=='s':
                T,pv=r[1:3]
                if T<0: out["s"].append([-1,-1,v]); continue
                pad=[0]*(s.k-s.kb); In=[T>>i&1 for i in range(s.kb)]
                out["s"].append([T,pv,v,s.small(G,[2*a-1 for a in In]+pad,r[3]),s.small(G,[1-2*(a or i==pv) for i,a in enumerate(In)]+pad,r[4])])
            elif r[0]=='o': S=set(r[2]); out["o"].append([r[1],r[2],v,s.small(G,[-1 if (i in S or r[1]>>i&1) else 1 for i in range(s.kb)]+[0]*(s.k-s.kb),r[3])])
            elif r[0]=='h': out["h"].append([r[1],v])
            elif r[0]=='c':
                if r[1]>=s.k or r[2]>=s.k: out["c"].append([r[1],r[2],v])
            else: out["q"].append([v]+r[1])
        return {a:b for a,b in out.items() if b or a=="D"}
def main():
    model,cells,num,fin,fout=sys.argv[1:6]; E=Ex(model); path,hs=next(l.strip().split(":") for l in open(cells) if l.startswith(num+":")); anc={}
    for d,h in enumerate(hs.split(";") if path else []): anc[path[:d]]=([int(x) for x in h.split(",")]+[0]*(E.k-E.kb))[:E.k]
    lines=lzma.open(fin,"rt").read().split("\n"); i=1; root=[]
    while lines[i].startswith("g "): root.append([int(x) for x in lines[i][2:].split(",")]); i+=1
    assert root==E.root; splits=dict(anc); o=lzma.open(fout,"wt",preset=6); ns=[0]*5; bad=0; ints=lambda z:[int(x) for x in z.split(",")]; dump=lambda r:o.write(json.dumps(r,separators=(",",":"))+"\n"); done=False; mxd=0
    def forms(p):
        G=list(root)
        for j,ch in enumerate(p): h=splits[p[:j]]; G.append(h if ch=="0" else [-x for x in h])
        return G
    while i<len(lines):
        l=lines[i]; i+=1
        if not l: continue
        if l.startswith("S "): _,p,h=l.split(); splits[p]=ints(h); dump({"p":p,"h":splits[p]}); continue
        if l.startswith("END"): done="done=1" in l; continue
        if l[0]=="E":
            p=l.split()[1]; ns[0]+=1; ns[3]+=1
            try: dump({"p":p,"e":E.empty(forms(p))})
            except ValueError as e: bad+=1; print("FAIL empty",p,e)
            continue
        if l[0] not in "LTX": raise SystemExit("unparsed "+l[:80])
        tag,p=l.split()[:2]; rows=[]
        while lines[i]!="e":
            z=lines[i].split(); i+=1
            if z[0]=='t': rows.append(('t',float(z[1])))
            elif z[0]=='c': rows.append(('c',int(z[1]),int(z[2]),float(z[3])))
            elif z[0]=='h': rows.append(('h',int(z[1]),float(z[2])))
            elif z[0]=='q': rows.append(('q',ints(z[1]),float(z[2])))
            elif z[0]=='o': rows.append(('o',int(z[1]),ints(z[2]),ints(z[5]),float(z[3])))
            elif z[0]=='s': rows.append(('s',int(z[1]),int(z[2]))+tuple(ints(x) for x in z[5::2])+(float(z[3]),))
            else: raise SystemExit("row "+z[0])
        i+=1; G=forms(p); c=None; ns[0]+=1; ns[1]+=tag=="T"; err=[]
        if tag=="L":
            for D0 in (4*10**3,4*10**4,4*10**5,4*10**6,4*10**8,4*10**10):
                try: c=E.leaf(G,rows,'round',D0); break
                except (ValueError,ZeroDivisionError) as e: err.append(str(e))
        if c is None and tag!="X":
            try: c=E.leaf(G,rows,'exact')
            except (ValueError,ZeroDivisionError) as e: err.append(str(e))
        if c is None:
            ns[2]+=1
            try: c=E.leaf(G,rows,'fb')
            except (ValueError,ZeroDivisionError) as e: err.append(str(e))
        if c is None:
            bad+=1
            if bad<=4: print("FAIL",tag,p,err)
            continue
        mxd=max(mxd,len(str(c["D"]))); dump({"p":p,**c})
    o.close(); print("cell",num,"leaves",ns[0],"tight",ns[1],"empty",ns[3],"fallback",ns[2],"failures",bad,"digits",mxd,"complete" if done else "INCOMPLETE",flush=True); return bad or not done
if __name__=="__main__": sys.exit(main())
