# root-system flags with facial reduction: null functions 1_tau*(D(v)-d) are projected out and imposed as linear equalities
import sys,os,time,math,pickle,numpy as np,scipy.sparse as sp,clarabel
from flagrs import *
from mr2 import reference
def raw(S,ks=None):
    "list of dict(kind, Fl, L0, tau, pats, T or (T1,T0), nulls=list of (i in Fl) )"
    out=[];seen=set();ks=ks or range(1,S.rk);AM={k:S.amalgams(k) for k in ks}
    def tens(Fl,p,rows,t,ind):
        a=S.restrict(Fl);b=S.restrict([p[i] for i in Fl]);w=S.wt if ind is None else S.wt*((S.P>>ind)&1);R={}
        for tau,pats in rows.items():
            q=(t==tau)&(w>0);n=len(pats);T=np.zeros((S.no,n,n));np.add.at(T,(S.orb[q],np.searchsorted(pats,a[q]),np.searchsorted(pats,b[q])),w[q]);R[tau]=(T+T.transpose(0,2,1))/2
        return R
    def sig(*Ts): return tuple(tuple(np.round((T**2).sum((1,2))*1e8).astype(np.int64))+tuple(np.round((T.sum(2)**3).sum(1)*1e8).astype(np.int64)) for T in Ts)
    for k in ks:
        for Fl,p,e,L0 in AM[k]:
            t=S.restrict(L0);a=S.restrict(Fl);rows={tau:np.unique(a[t==tau]) for tau in np.unique(t)}
            nul=[i for i in Fl if i not in S.span(L0)]
            for tau,T in tens(Fl,p,rows,t,None).items():
                h=('P',T.shape[1])+sig(T)
                if h not in seen: seen.add(h);out.append(dict(kind='P',Fl=Fl,L0=L0,pats=rows[tau],T=[T],nulls=[(i,) for i in nul]))
            done=set()
            for i in nul:
                for sg in (1,-1):
                    if L0 and sg!=e[L0[0]]: continue
                    j=S.r.ix.get(tuple(int(x) for x in S.V[i]-sg*e[i]*S.V[p[i]]))
                    if j is None: continue
                    fl=S.span(set(L0)|{i})
                    if set(fl)==set(Fl): h0=tuple(range(S.m))
                    else:
                        c=[q for q in S.G if all(q[0][x]==x for x in fl) and len({q[1][x] for x in fl})==1 and frozenset(q[0][x] for x in Fl)&frozenset(Fl)==fl]
                        c=[q for q in c if S.rank(set(Fl)|{q[0][x] for x in Fl})==2*k-S.rank(fl) and summand(S.C[sorted(set(Fl)|{q[0][x] for x in Fl})],2*k-S.rank(fl))]
                        if not c: continue
                        h0=c[0][0]
                    R1=tens(Fl,p,rows,t,j);R0=tens(Fl,h0,rows,t,None)
                    for tau in R1:
                        h=('L',R1[tau].shape[1])+sig(R1[tau],R0[tau])
                        if h in seen: continue
                        seen.add(h);out.append(dict(kind='L',Fl=Fl,L0=L0,pats=rows[tau],T=[R1[tau],R0[tau]],fl=sorted(fl),nulls=[(x,) for x in Fl if x not in fl]))
    return out
def load3(nm):
    f=nm+'_3.pkl'
    if not os.path.exists(f): S=Sys(nm);R=raw(S);pickle.dump((S,R),open(f,'wb'))
    return pickle.load(open(f,'rb'))
class Prob:
    def __init__(s,S,R,d,zr):
        s.S,s.d=S,d;eq=[np.r_[np.ones(S.no)],S.dens];rhs=[1.,d];s.B=[]
        for r in R:
            n=len(r['pats']);N=[]
            if r['kind']=='P':
                for (i,) in r['nulls']: N.append(((r['pats']>>r['Fl'].index(i))&1)-d)
            else:
                mk=sum(1<<r['Fl'].index(i) for i in r['fl']);sg=r['pats']&mk
                for (i,) in r['nulls']:
                    for u in np.unique(sg): N.append((((r['pats']>>r['Fl'].index(i))&1)-d)*(sg==u))
            T=r['T'];g=np.sqrt(np.maximum(np.einsum('oii,o->i',T[-1],zr),1e-5))
            if N:
                N=np.array(N,float).T
                for M in T: E=np.einsum('oij,jk->oik',M,N).reshape(S.no,-1).T;eq+=list(E);rhs+=[0.]*len(E)
                # complement of the null space, in scaled coordinates
                Ns=N*g[:,None];U,sv,_=np.linalg.svd(Ns,full_matrices=True);rk=int((sv>1e-9*sv[0]).sum());Q=U[:,rk:]/g[:,None]
            else: Q=np.diag(1/g)
            if Q.shape[1]==0: continue
            s.B.append((r['kind'],[np.einsum('ia,oij,jb->oab',Q,M,Q,optimize=True) for M in T]))
        E=np.array(eq);rhs=np.array(rhs);nr=np.linalg.norm(E,axis=1);k=nr>1e-12;E=E[k]/nr[k,None];rhs=rhs[k]/nr[k]
        U,sv,Vt=np.linalg.svd(np.c_[E,rhs],full_matrices=False);rk=int((sv>1e-9*sv[0]).sum());s.E=Vt[:rk,:-1];s.r=Vt[:rk,-1]
    def solve(s,coef,maxtime=60,tol=1e-9):
        "coef = (c1,c0): localizer c1*M1 + c0*M0 + delta*I >=0"
        S=s.S;nz=S.no;A=[np.c_[s.E,np.zeros(len(s.E))],np.c_[-np.eye(nz),np.zeros(nz)]];b=[s.r,np.zeros(nz)];K=[clarabel.ZeroConeT(len(s.E)),clarabel.NonnegativeConeT(nz)]
        for kind,T in s.B:
            M=T[0] if kind=='P' else coef[0]*T[0]+coef[1]*T[1];n=M.shape[1];j,i=np.tril_indices(n);sc=np.where(i==j,1,math.sqrt(2));A.append(np.c_[-(M[:,i,j]*sc).T,np.where((i==j)&(kind=='L'),-1.,0.)]);b.append(np.zeros(len(i)));K.append(clarabel.PSDTriangleConeT(n))
        A=np.vstack(A);A[np.abs(A)<1e-13]=0;q=np.zeros(nz+1);q[-1]=1;st=clarabel.DefaultSettings();st.verbose=False;st.time_limit=maxtime;st.tol_gap_abs=st.tol_gap_rel=st.tol_feas=tol
        r=clarabel.DefaultSolver(sp.csc_matrix((nz+1,nz+1)),q,sp.csc_matrix(A),np.concatenate(b),K,st).solve();return dict(st=str(r.status),delta=r.x[-1],dual=r.obj_val_dual,z=np.array(r.x[:-1]),res=max(r.r_prim,r.r_dual),time=r.solve_time)
if __name__=='__main__':
    nm=sys.argv[1];t0=time.time();S,R=load3(nm);ref=reference(S);zr=np.mean([z for _,_,z,_ in ref],axis=0)*.9+.1*S.osz/S.osz.sum()
    print(nm,'orbits',S.no,'blocks P',sum(r['kind']=='P' for r in R),'L',sum(r['kind']=='L' for r in R),'max',max(len(r['pats']) for r in R),f'{time.time()-t0:.0f}s',flush=True)
    from harm import S as SETS,sym,lam
    if sys.argv[2]!='none':
        for g,d,z,ex in ref:
            if not ex or not(sys.argv[2]=='all' or g in sys.argv[2].split(',')): continue
            md,D=SETS[g];ch,La=lam(md,sym(md,D));rt=-min(La[c] for c in ch if any(c))/len(sym(md,D));P=Prob(S,R,d,zr);e=min(np.linalg.eigvalsh(np.tensordot(z,T[0] if k=='P' else T[0]+rt*d*T[1],1))[0] for k,T in P.B);r=P.solve((1.,(rt+1e-4)*d))
            print(f'   control {g}: eq res {np.abs(P.E@z-P.r).max():.0e} min eig {e:.0e} rank eq {len(P.r)}/{S.no} | solver at true rho {rt:.4f}: delta {r["delta"]:.1e} dual {r["dual"]:.1e} {r["st"]} {r["time"]:.0f}s',flush=True)
    ds,rs=[list(map(float,x.split(','))) for x in sys.argv[3:5]]
    for d in ds:
        P=Prob(S,R,d,zr);print(f'{nm} d={d:.3f} eq rank {len(P.r)} | '+'  '.join(f'{rr:.2f}:{r["dual"]:.1e}({r["st"][:6]},{r["res"]:.0e})' for rr in rs for r in [P.solve((1.,rr*d))])+f' ({time.time()-t0:.0f}s)',flush=True)
