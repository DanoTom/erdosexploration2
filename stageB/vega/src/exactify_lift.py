#!/usr/bin/env python3
"""exactify_lift.py lift.txt cells.txt path raw.out.xz out.jsonl.xz -- turns the floating-point output of vegalift into
exact integers. NOT trusted: ../verify_vega.py checks everything again, from its own definitions."""
import sys, lzma, json
from fractions import Fraction as Fr
from math import gcd
from flint import fmpz_mat, fmpq_mat
import os
TLQ=float(os.environ.get('TLQ','45')); TLR=float(os.environ.get('TLR','70'))
fr=lambda q: Fr(int(q.p),int(q.q))
def lcm(a,b): return a//gcd(a,b)*b
class Ex:
    def __init__(s,model):
        s.model=model; s.note=''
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
        for att in range(4):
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
        return s.solve_basis(cols,tag,A,rhs,e,nrm)
    def solve_tight(s,G,rows,tries=6):
        """leaf whose optimum is exactly 1/50: exact points of the cell where 1/50 is attained decide which terms must vanish"""
        import sys as _s, random, time, itertools, highspy, numpy as np
        from scipy.sparse import csc_matrix
        old=_s.argv; _s.argv=['x',s.model]; import face; _s.argv=old
        k=s.k; inf=highspy.kHighsInf; S=highspy.HighsBasisStatus; pure=[('c',a,b) for a in range(len(G)) for b in range(max(a,k),len(G))]+[('h',i) for i in range(len(s.H))]; seen=set(); cand=[]; sq=[]
        for r in rows:
            if r[0] in 'soq' and repr(r[:3] if r[0]!='q' else r[1]) not in seen: seen.add(repr(r[:3] if r[0]!='q' else r[1])); (sq if r[0]=='q' else cand).append(r)
        fn=[sum(v*v for v in g)**.5 for g in G]; norm=lambda r: 50*fn[r[1]]*fn[r[2]] if r[0]=='c' else 50.*sum(v*v for v in r[1]) if r[0]=='q' else 50. if r[0]=='h' else 200.
        def lp(cols,nr,cost,lo,up,extra,strat=1):
            h=highspy.Highs(); n=len(cols); M=csc_matrix(np.vstack([np.array(cols,float).T/nr,extra]))
            for o,v in dict(output_flag=False,threads=1,primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10,time_limit=90.,simplex_strategy=strat).items(): h.setOptionValue(o,v)
            p=highspy.HighsLp(); p.num_col_=n; p.num_row_=s.N+1; p.col_cost_=cost; l=np.zeros(n)
            if extra[-1]==0 and cost[-1]==1: l[-1]=-inf
            p.col_lower_=l; p.col_upper_=np.full(n,inf); p.row_lower_=lo; p.row_upper_=up; p.a_matrix_.format_=highspy.MatrixFormat.kColwise; p.a_matrix_.start_=M.indptr; p.a_matrix_.index_=M.indices; p.a_matrix_.value_=M.data; h.passModel(p); h.run(); return h
        # 1. dual solution -> numerical tight point (column generation over the products)
        tag=pure+cand+sq; nr=np.array([norm(r) for r in tag]); C=np.array([s.col(G,r) for r in tag],float).T/nr; e=np.array([1. if r[0] in 'so' else 0. for r in tag])
        h=highspy.Highs(); t0=time.time()
        for o,v in dict(output_flag=False,threads=1,primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10,time_limit=30.).items(): h.setOptionValue(o,v)
        h.addVar(-inf,inf); h.changeColCost(0,1.); none=np.array([],dtype=np.int32)
        for i in range(s.N): h.addRow(-inf,0.,1,np.array([0],dtype=np.int32),np.array([-float(s.sq[i])]))
        h.addRow(1.,1.,0,none,np.array([])); inn=np.zeros(len(tag),bool); act=[j for j,r in enumerate(tag) if r[0]!='c']; y=None; pos=[]
        direct=''; NN=None
        for stage in range(2):
            for it in range(200):
                for j in act: inn[j]=True; pos.append(j); z=np.append(C[:,j],e[j]); nz=np.nonzero(z)[0].astype(np.int32); h.addCol(0.,0.,inf,len(nz),nz,z[nz])
                h.setOptionValue("simplex_strategy",4 if it else 1); h.run()
                if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
                    st0=str(h.getModelStatus()).split('.')[-1]+" %.0fs"%(time.time()-t0)
                    for tol_,str_ in ((1e-9,4),(1e-8,1),(1e-7,4)):       # looser tolerance: the refinement repairs the precision
                        h.clearSolver(); h.setOptionValue("primal_feasibility_tolerance",tol_); h.setOptionValue("dual_feasibility_tolerance",tol_); h.setOptionValue("simplex_strategy",str_); h.setOptionValue("time_limit",h.getRunTime()+25.); h.run(); st0+=" %g:%s"%(tol_,str(h.getModelStatus()).split('.')[-1])
                        if h.getModelStatus()==highspy.HighsModelStatus.kOptimal: break
                    direct+=st0+"; "
                    if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: raise ValueError("tight: first LP "+direct)
                d=np.array(h.getSolution().row_dual); rc=-(d[:s.N]@C)-d[s.N]*e; rc[inn]=0; bad=np.nonzero(rc<-1e-10)[0]
                if not len(bad): break
                act=list(bad[np.argsort(rc[bad])[:300]])
            # the basis of this solution may already be exact
            b=h.getBasis(); J=[j for j,q in enumerate(b.col_status) if q==S.kBasic]; T=[i for i,q in enumerate(b.row_status) if q!=S.kBasic]; direct=direct+""
            if len(J)==len(T) and J[0]==0 and T[-1]==s.N:
                cj=[[-v for v in s.sq]]+[s.col(G,tag[pos[j-1]]) for j in J[1:]]; ej=[0]+[4 if tag[pos[j-1]][0] in 'so' else 0 for j in J[1:]]
                try:
                    xx=fmpz_mat([[cv[i] if i<s.N else ev_ for cv,ev_ in zip(cj,ej)] for i in T]).solve(fmpz_mat([[0]]*(len(T)-1)+[[1]])); xx=[fr(xx[i,0]) for i in range(len(J))]; Tset=set(T)
                    if xx[0]<=1 and min(xx[1:])>=0 and all(sum(v*cv[i] for v,cv in zip(xx,cj) if cv[i])<=0 for i in range(s.N) if i not in Tset): s.note="LP1 basis exact %.1fs"%(time.time()-t0); return [tag[pos[j-1]] for j in J[1:]],xx[1:]
                    direct+="basis t-1 %.1g min %.1g; "%(float(xx[0]-1),float(min(xx[1:])))
                except ZeroDivisionError: direct+="singular; "; xx=None
                # iterative refinement: keep an accurate x, solve for the scaled correction, test the exact basic solution each time
                JJ=[-1 if j==0 else pos[j-1] for j in J]; TT=list(T); hx=np.array(h.getSolution().col_value); fN=lambda j: Fr(1) if j<0 else Fr(float(nr[j])); cache={}
                def colF(j):
                    if j not in cache: cache[j]=[Fr(-q) for q in s.sq] if j<0 else [Fr(q)/fN(j) for q in s.col(G,tag[j])]
                    return cache[j]
                if xx is not None and min(xx[1:])>-1e-6: X={j:(v/50 if j<0 else v*fN(j)/50) for j,v in zip(JJ,xx)}
                else: X={(-1 if q==0 else pos[q-1]):Fr(float(hx[q])) for q in range(len(hx)) if hx[q]!=0}; X.setdefault(-1,Fr(1,50))
                def activity(X):
                    r=[Fr(0)]*s.N
                    for j,v in X.items():
                        if v:
                            c=colF(j)
                            for i in range(s.N):
                                if c[i]: r[i]+=v*c[i]
                    return r
                TS=set(TT); ac=activity(X); sl=[Fr(0) if i in TS else -ac[i] for i in range(s.N)]; dd=d.copy(); SC=1e5; tr=time.time()
                for rf in range(8):
                    if time.time()-tr>TLR: direct+="refine: time; "; break
                    rc=-(dd[:s.N]@C)-dd[s.N]*e; rc0=1.+float(dd[:s.N]@np.array(s.sq,float)); use=[-1]+sorted(set(j for j in JJ if j>=0)|set(j for j,v in X.items() if j>=0 and v)|set(int(j) for j in np.nonzero(rc<1e-4)[0])); iu={j:q for q,j in enumerate(use)}
                    nu=len(use); n2=nu+s.N; fsc=Fr(SC); lo=np.zeros(n2)
                    for j,v in X.items(): lo[iu[j]]=-float(fsc*v)
                    lo[0]=-inf; lo[nu:]=[-float(fsc*q) for q in sl]; rhs=np.array([float(-fsc*(ac[i]+sl[i])) for i in range(s.N)]+[float(fsc*(1-sum(v for j,v in X.items() if j>=0 and e[j])))])
                    col=lambda j: np.append(-np.array(s.sq,float),0.) if j<0 else np.append(C[:,j],e[j])
                    M=csc_matrix(np.hstack([np.array([col(j) for j in use]).T,np.vstack([np.eye(s.N),np.zeros(s.N)])]))
                    p=highspy.HighsLp(); p.num_col_=n2; p.num_row_=s.N+1; p.col_cost_=np.concatenate([[SC*rc0],SC*rc[use[1:]],-SC*dd[:s.N]]); p.col_lower_=lo; p.col_upper_=np.full(n2,inf); p.row_lower_=rhs; p.row_upper_=rhs
                    p.a_matrix_.format_=highspy.MatrixFormat.kColwise; p.a_matrix_.start_=M.indptr; p.a_matrix_.index_=M.indices; p.a_matrix_.value_=M.data; ok2=False
                    for st_ in (4,1):
                        h2=highspy.Highs()
                        for o_,v_ in dict(output_flag=False,threads=1,presolve="off",solver="simplex",simplex_strategy=st_,small_matrix_value=1e-12,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,time_limit=20.).items(): h2.setOptionValue(o_,v_)
                        h2.passModel(p)
                        if len(JJ)==len(TT):
                            B=highspy.HighsBasis(); cs=[S.kLower]*n2; cs[0]=S.kZero
                            for j in JJ: cs[iu[j]]=S.kBasic
                            for i in range(s.N):
                                if i not in TS: cs[nu+i]=S.kBasic
                            B.col_status=cs; B.row_status=[S.kLower]*(s.N+1); B.valid=True; h2.setBasis(B)
                        h2.run()
                        if h2.getModelStatus()==highspy.HighsModelStatus.kOptimal: ok2=True; break
                    if not ok2:
                        direct+="refine S=%.0g: %s; "%(SC,str(h2.getModelStatus()).split('.')[-1])
                        if SC<=1e3: break
                        SC/=100; continue
                    sol=h2.getSolution(); zz=np.array(sol.col_value); b2=h2.getBasis().col_status
                    for q in range(nu):
                        if zz[q]!=0: X[use[q]]=X.get(use[q],Fr(0))+Fr(float(zz[q]))/fsc
                    for i in range(s.N): sl[i]+=Fr(float(zz[nu+i]))/fsc
                    X={j:(v if j<0 else max(v,Fr(0))) for j,v in X.items() if v or j<0}; sl=[max(q,Fr(0)) for q in sl]; ac=activity(X); dd=dd+np.array(sol.row_dual)/SC
                    JJ=[use[q] for q in range(nu) if b2[q]==S.kBasic]; TT=[i for i in range(s.N) if b2[nu+i]!=S.kBasic]+[s.N]; it2=h2.getInfo().simplex_iteration_count; TS=set(TT)
                    if len(JJ)!=len(TT) or not JJ or JJ[0]!=-1: direct+="refine: shape; "; SC*=30; continue
                    cj=[[-v for v in s.sq]]+[s.col(G,tag[j]) for j in JJ[1:]]; ej=[0]+[4 if tag[j][0] in 'so' else 0 for j in JJ[1:]]
                    try: xx=fmpz_mat([[cv[i] if i<s.N else ev_ for cv,ev_ in zip(cj,ej)] for i in TT]).solve(fmpz_mat([[0]]*(len(TT)-1)+[[1]])); xx=[fr(xx[i,0]) for i in range(len(JJ))]
                    except ZeroDivisionError: direct+="refine: singular; "; SC*=30; continue
                    if xx[0]<=1 and min(xx[1:])>=0 and all(sum(v*cv[i] for v,cv in zip(xx,cj) if cv[i])<=0 for i in range(s.N) if i not in TS): s.note="refined %d exact %.1fs"%(rf+1,time.time()-t0); return [tag[j] for j in JJ[1:]],xx[1:]
                    direct+="refine S=%.0g it %d t-1 %.1g min %.1g; "%(SC,it2,float(xx[0]-1),float(min(xx[1:])))
                    if it2==0 and min(xx[1:])>=0: break           # the basis is optimal: 1/50 is not reached with these terms
                    SC=min(SC*30,1e11)
            if stage: break
            # squares that vanish on every pentagon structure which touches the cell, cutting the dual solution
            import multi
            def Ymat(d):
                Y=np.zeros((k,k)); y=-d[:s.N]; c=0
                for i in range(k):
                    for j in range(i,k): Y[i,j]=Y[j,i]=y[c]; c+=1
                return Y
            Y=Ymat(d); ev,U=np.linalg.eigh(Y); v=U[:,-1]; om=5*v/v[:s.kb].sum(); GA=np.array(G,float); sups=[]
            for sup in multi.alltypes(om):
                q_=multi.touch(sup,om,GA,tries=3)
                if q_[0]<3e-4: dead=[j for i,(p_,q__) in enumerate(face.P) for j in (s.kb+2*i,s.kb+2*i+1) if (p_ if j==s.kb+2*i else q__) not in sup]; sups.append((sup,dead))
            sups=[a for a in sups if not any(b is not a and all(q in b[0] and set(c)<=set(b[0][q]) for q,c in a[0].items()) and (a[0]!=b[0]) for b in sups)]
            direct+="multi %d types; "%len(sups)
            if not sups: break
            NN=np.array(multi.common(sups),dtype=object)
            if not len(NN): break
            Nf=NN.astype(float); nrm=np.sqrt((Nf**2).sum(1)); Nn=Nf/nrm[:,None]; added=0; act=[]
            for rd in range(60):
                Y=Ymat(d); w_,W=np.linalg.eigh(Nn@Y@Nn.T); newq=[]
                for i in range(len(w_)):
                    if w_[i]<-1e-15 and len(newq)<8:
                        c=W[:,i]/nrm; c=c/np.abs(c).max(); l=[int(sum(int(round(256*a))*int(b) for a,b in zip(c,NN[:,j]))) for j in range(k)]; g=int(np.gcd.reduce([abs(a) for a in l])) or 1; newq.append(('q',[a//g for a in l]))
                newq=[r for r in newq if not any(r==t for t in tag)]
                if not newq or time.time()-t0>TLQ: break
                for r in newq:
                    tag.append(r); nr=np.append(nr,norm(r)); cc=np.array(s.col(G,r),float)/nr[-1]; C=np.hstack([C,cc[:,None]]); e=np.append(e,0.); inn=np.append(inn,True); pos.append(len(tag)-1); nz=np.nonzero(cc)[0].astype(np.int32); h.addCol(0.,0.,inf,len(nz),nz,cc[nz]); added+=1
                for it2_ in range(50):
                    h.setOptionValue("simplex_strategy",4); h.setOptionValue("time_limit",h.getRunTime()+30.); h.run()
                    if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: break
                    d=np.array(h.getSolution().row_dual); rc=-(d[:s.N]@C)-d[s.N]*e; rc[inn]=0; bad=np.nonzero(rc<-1e-10)[0]
                    if not len(bad): break
                    for j in bad[np.argsort(rc[bad])[:300]]: inn[j]=True; pos.append(j); z=np.append(C[:,j],e[j]); nz=np.nonzero(z)[0].astype(np.int32); h.addCol(0.,0.,inf,len(nz),nz,z[nz])
                if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: break
            direct+="squares %d rounds %d t-1/50 %.1g %.0fs; "%(added,rd,h.getInfo().objective_function_value-.02,time.time()-t0)
        y=-d[:s.N]; Y=np.zeros((k,k)); c=0
        for i in range(k):
            for j in range(i,k): Y[i,j]=Y[j,i]=y[c]; c+=1
        info=direct+"LP1 it %d %.1fs t-1/50=%.1g; "%(it,time.time()-t0,h.getInfo().objective_function_value-.02)
        ev,U=np.linalg.eigh(Y); v=U[:,-1]; om=5*v/v[:s.kb].sum(); idn=face.identify(om)
        if idn is None: raise ValueError("tight: no type "+info)
        res,dead,sup=idn; x0=face.fit(om,sup)[1]; R=random.Random(5); pts=[]
        GF=np.array(G,float); GFn=np.abs(GF).max(1); x0={q:max(v,1e-6) for q,v in x0.items()}; info+='type %.1fs '%(time.time()-t0)
        for t in range(3000):
            sc=[0,1e-4,1e-3,1e-2,.05][t%5]; x={q:v*(1+sc*R.uniform(-1,1)) for q,v in x0.items()}
            for d in range(5):
                z=sum(v for q,v in x.items() if q[1]==d)
                for q in x:
                    if q[1]==d: x[q]/=z
            wf=np.array([float(a) for a in face.model(sup,x)]); wf[dead]=np.maximum(om[dead],0)
            if ((GF@wf)/GFn).min()<-1e-7: continue
            x={q:Fr(max(1,round(10**7*v)),10**7) for q,v in x.items()}
            for d in range(5):
                z=sum(v for q,v in x.items() if q[1]==d)
                for q in x:
                    if q[1]==d: x[q]/=z
            w=face.model(sup,x); w=[Fr(a) for a in w]
            for j in dead: w[j]=Fr(max(0,round(om[j]*10**6)),10**6)
            if all(sum(a*b for a,b in zip(g,w) if a)>=0 for g in G): pts.append(w)
            if len(pts)>=12: break
        N=[l for l in face.span(sup,dead)]
        info+='pts %d %.1fs '%(len(pts),time.time()-t0)
        num=not pts
        if num: wf=[float(a) for a in face.model(sup,x0)]; pts=[[max(0.,float(om[j])) if j in dead else a for j,a in enumerate(wf)]]      # the cell only touches the face: decide with tolerances
        z0=lambda v,sc,tol: abs(v)<=tol*sc if num else v==0
        # 2. keep only the terms that vanish at the exact points; the rows of positive monomials become equations
        gz=[[(0 if z0(q,fn[a_],3e-4) else q) for q in (sum(a*b for a,b in zip(g,w) if a) for w in pts)] for a_,g in enumerate(G)]; ix=[(i,j) for i in range(k) for j in range(i,k)]
        val=lambda col,w: sum(cc*w[i]*w[j] for cc,(i,j) in zip(col,ix) if cc)
        keep=[r for r in pure if r[0]=='c' and all(a==0 or b==0 for a,b in zip(gz[r[1]],gz[r[2]]))]+[r for r in pure if r[0]=='h' and all(z0(val(s.H[r[1]],w),1,1e-3) for w in pts)]
        keep+=[r for r in cand if all(z0(val(s.col(G,r),w)-100,100,1e-3) for w in pts)]        # 200*cost = 4 s^2 with s = 5
        sqs=[r for r in sq if all(z0(sum(a*b for a,b in zip(r[1],w)),sum(v*v for v in r[1])**.5,1e-6) for w in pts)]; have=set(tuple(r[1]) for r in sqs)
        for a in range(len(N)):
            for l in [N[a]]+[[p+q*z for p,q in zip(N[a],N[b])] for b in range(a) for z in (1,-1)]:
                if tuple(l) not in have: have.add(tuple(l)); sqs.append(('q',l,0.))
        used=set(r[1:3] for r,q in zip(tag,inn) if q and r[0]=='c'); keep+=sqs; full=keep; keep=[r for r in keep if r[0]!='c' or r[1:3] in used]; info+='of %d '%len(full); eq=[any(w[i]*w[j]>(1e-3 if num else 0) for w in pts) for i,j in ix]; cols=[s.col(G,r) for r in keep]; nr=np.array([norm(r) for r in keep]); rhs=np.array(s.sq,float)/50; e=np.array([1. if r[0] in 'so' else 0. for r in keep]); why=[]
        info+='keep %d %.1fs '%(len(keep),time.time()-t0)
        ids=set(repr(r[:3]) if r[0]!='q' else repr(r[1]) for r in full); ID=lambda r: repr(r[:3]) if r[0]!='q' else repr(r[1]); names=[None]+[tag[q] for q in pos]; have2=set(ID(r) for r in names[1:])
        h.changeColBounds(0,.02,.02); h.changeColCost(0,0.)
        for q,r in enumerate(names):
            if r is not None and ID(r) not in ids: h.changeColBounds(q,0.,0.)
        for r in full:
            if r[0]=='q' and ID(r) not in have2: z=np.array(s.col(G,r),float)/norm(r); nz=np.nonzero(z)[0].astype(np.int32); h.addCol(0.,0.,inf,len(nz),nz,z[nz]); names.append(r)
        for q in range(s.N):
            if eq[q]: h.changeRowBounds(q,0.,0.)
        allin=False
        for att in range(tries):
            if att and not (allin and att==1):
                rng=np.random.default_rng(att)
                for q in range(1,len(names)): h.changeColCost(q,float(rng.random()))
            h.setOptionValue("simplex_strategy",[4,1][att%2]); h.setOptionValue("time_limit",h.getRunTime()+30.); h.run()
            if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: 
                why.append("status "+str(h.getModelStatus()).split('.')[-1]+" %.1fs"%(time.time()-t0))
                break
                allin=True; have3=set(ID(r) for r in names[1:])            # not enough columns: add all the admissible ones
                for r in full:
                    if ID(r) not in have3: z=np.append(np.array(s.col(G,r),float)/norm(r),1. if r[0] in 'so' else 0.); nz=np.nonzero(z)[0].astype(np.int32); h.addCol(0.,0.,inf,len(nz),nz,z[nz]); names.append(r)
                continue
            why.append('lp %.1fs'%(time.time()-t0)); os.environ.get('NOTE') and print(info,why,flush=True)
            keep=names; cols=[None if r is None else s.col(G,r) for r in names]
            b=h.getBasis(); J=[j for j,q in enumerate(b.col_status) if q==S.kBasic and j]; T=[i for i,q in enumerate(b.row_status) if q!=S.kBasic]
            # equations may be dependent: exact elimination on the basic columns with all equations and active rows
            M=[[cols[j][i] for j in J]+[s.sq[i]] for i in range(s.N) if eq[i] or i in set(T)]+[[4 if keep[j][0] in 'so' else 0 for j in J]+[1]]
            Q,rk=fmpq_mat(fmpz_mat(M)).rref(); n=len(J); piv=[next(c for c in range(n+1) if Q[i,c]!=0) for i in range(rk)]
            if n in piv: why.append("inconsistent"); continue
            x=[Fr(0)]*n
            for i,c in enumerate(piv): x[c]=fr(Q[i,n])
            if min(x)<0: why.append("neg %.1g"%float(min(x))); continue
            if any(s.sq[i]-sum(x[q]*cols[j][i] for q,j in enumerate(J) if cols[j][i])<0 for i in range(s.N)): why.append("slack"); continue
            s.note=info+'LP2 %.1fs att %d'%(time.time()-t0,att); return [keep[j] for j in J],x
        raise ValueError(info+"tight: pts %d keep %d (%d cand) "%(len(pts),len(keep),int(e.sum()))+" ".join(why))
    def solve_basis(s,cols,tag,A,rhs,e,nrm):
        """vertex from the basis that HiGHS reports, solved exactly"""
        import highspy, numpy as np
        from scipy.sparse import csc_matrix
        n=A.shape[1]; M=csc_matrix(np.vstack([A,e[None,:]])); inf=highspy.kHighsInf; S=highspy.HighsBasisStatus; why=[]
        for att in range(10):
            h=highspy.Highs(); rng=np.random.default_rng(100+att)
            for o,v in dict(output_flag=False,threads=1,primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-9,time_limit=60.,simplex_strategy=[4,1][att%2],presolve=["off","on"][att//2%2]).items(): h.setOptionValue(o,v)
            lp=highspy.HighsLp(); lp.num_col_=n; lp.num_row_=s.N+1; lp.col_cost_=rng.random(n)*(0 if att==0 else 1); lp.col_lower_=np.zeros(n); lp.col_upper_=np.full(n,inf); lp.row_lower_=np.append(np.full(s.N,-inf),1.); lp.row_upper_=np.append(rhs,1.)
            lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=M.indptr; lp.a_matrix_.index_=M.indices; lp.a_matrix_.value_=M.data; h.passModel(lp); h.run()
            if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: why.append(str(h.getModelStatus())[-12:]); continue
            b=h.getBasis(); J=[j for j,q in enumerate(b.col_status) if q==S.kBasic]; T=[i for i,q in enumerate(b.row_status) if q!=S.kBasic]
            if len(J)!=len(T): why.append("shape"); continue
            B=[[cols[j][i] for j in J] if i<s.N else [4 if tag[j][0] in 'so' else 0 for j in J] for i in T]; r=[[s.sq[i]] if i<s.N else [1] for i in T]
            try: x=fmpz_mat(B).solve(fmpz_mat(r))
            except ZeroDivisionError: why.append("singular"); continue
            x=[fr(x[i,0]) for i in range(len(J))]
            if min(x)<0: why.append("neg %.1g"%float(min(x)*0+min(x))); continue
            if any(s.sq[i]-sum(x[q]*cols[j][i] for q,j in enumerate(J) if cols[j][i])<0 for i in set(range(s.N))-set(T)): why.append("slack"); continue
            return [tag[j] for j in J],x
        raise ValueError("no exact vertex: "+" ".join(why))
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
            rows,x={'exact':s.exact,'tight':s.solve_tight,'fb':s.solve_fb}[mode](G,rows); D=1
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
import os
def main():
    SH=[int(q) for q in os.environ.get('SHARD','0/1').split('/')]; cnt=-1; only=set(sys.argv[6:]); model,cells,num,fin,fout=sys.argv[1:6]; E=Ex(model); path,hs=next(l.strip().split(":") for l in open(cells) if l.startswith(num+":")); anc={}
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
        if l.startswith("S "): _,p,h=l.split(); splits[p]=ints(h); SH[0]==0 and dump({"p":p,"h":splits[p]}); continue
        if l.startswith("END"): done="done=1" in l; continue
        if l[0]=="E":
            p=l.split()[1]; ns[0]+=1; ns[3]+=1
            try: SH[0]==0 and dump({"p":p,"e":E.empty(forms(p))})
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
        i+=1
        if only and p not in only: continue
        cnt+=1
        if cnt%SH[1]!=SH[0]: continue
        G=forms(p); c=None; ns[0]+=1; ns[1]+=tag=="T"; err=[]
        if tag=="L":
            for D0 in (4*10**3,4*10**4,4*10**5,4*10**6,4*10**8,4*10**10):
                try: c=E.leaf(G,rows,'round',D0); break
                except (ValueError,ZeroDivisionError) as e: err.append(str(e))
        if c is None and tag!="X":
            try: c=E.leaf(G,rows,'exact')
            except (ValueError,ZeroDivisionError) as e: err.append(str(e))
        if c is None and tag=="X":
            try: c=E.leaf(G,rows,'tight')
            except (ValueError,ZeroDivisionError) as e: err.append(str(e))
            if os.environ.get('NOTE'): print(p[-12:],err[-1] if c is None else E.note,flush=True)
        if c is None and tag!="X":
            ns[2]+=1
            try: c=E.leaf(G,rows,'fb')
            except (ValueError,ZeroDivisionError) as e: err.append(str(e))
        if c is None:
            bad+=1
            print("FAIL",tag,p,err,flush=True)
            continue
        mxd=max(mxd,len(str(c["D"]))); dump({"p":p,**c})
    if os.environ.get("NOTE"): print(E.note)
    o.close(); print("cell",num,"leaves",ns[0],"tight",ns[1],"empty",ns[3],"fallback",ns[2],"failures",bad,"digits",mxd,"complete" if done else "INCOMPLETE",flush=True); return bad or not done
if __name__=="__main__": sys.exit(main())
