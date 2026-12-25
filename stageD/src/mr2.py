# min rho = -lmin/d forced by a root-system law (direct clarabel); blocks as sparse tensors
import sys;from flagrs import *;import clarabel,scipy.sparse as sp
def sparse(T):
    o,i,j=np.nonzero(T);k=i<=j;return T.shape[1],i[k],j[k],o[k],T[o[k],i[k],j[k]]
def load(nm):
    f=nm+'_b.pkl'
    if not os.path.exists(f):
        S=Sys(nm);psd,loc=blocks(S,list(range(1,S.rk)));pickle.dump((S,[sparse(T) for _,_,T in psd],[(sparse(T1),sparse(T0)) for _,_,T1,T0 in loc]),open(f,'wb'))
    return pickle.load(open(f,'rb'))
def cone(blk,nz,extra=None):
    n,i,j,o,w=blk;m=n*(n+1)//2;M=sp.csr_matrix((-w*np.where(i==j,1,math.sqrt(2)),(j*(j+1)//2+i,o)),shape=(m,nz));return M,clarabel.PSDTriangleConeT(n)
def rescale(blk,zr,s=None):
    n,i,j,o,w=blk
    if s is None:
        g=np.zeros(n);k=i==j;np.add.at(g,i[k],w[k]*zr[o[k]]);s=1/np.sqrt(np.maximum(g,1e-6))
    return (n,i,j,o,w*s[i]*s[j]),s
REAL=[('C13 cubes',),('Clebsch',),('Z41 quartic',),('Z29',),('Z19',),('Z101 quintic',),('Z71 quintic',),('C5',)]
def reference(S):
    f=S.r.name+'_ref.pkl'
    if os.path.exists(f): return pickle.load(open(f,'rb'))
    out=reference0(S);pickle.dump(out,open(f,'wb'));return out
def reference0(S):
    from harm import S as SETS,sym
    out=[]
    for (g,) in REAL: md,D=SETS[g];D=sym(md,D);z,ex=law(S,md,D);out.append((g,len(D)/int(np.prod(md)),z,ex))
    return out
def solve(S,psd,loc,d,rho,maxtime=60):
    nz=S.no;A=[sp.csr_matrix(np.vstack([np.r_[np.ones(nz),0],np.r_[S.dens,0]])),sp.hstack([-sp.identity(nz),sp.csr_matrix((nz,1))])];b=[np.r_[1.,d],np.zeros(nz)];K=[clarabel.ZeroConeT(2),clarabel.NonnegativeConeT(nz)]
    for q in psd: M,c=cone(q,nz);A.append(sp.hstack([M,sp.csr_matrix((M.shape[0],1))]));b.append(np.zeros(M.shape[0]));K.append(c)
    for q1,q0 in loc:
        M1,c=cone(q1,nz);M0,_=cone(q0,nz);n=q1[0];dg=[j*(j+1)//2+j for j in range(n)];A.append(sp.hstack([M1+rho*d*M0,sp.csr_matrix((-np.ones(n),(dg,np.zeros(n,int))),shape=(n*(n+1)//2,1))]));b.append(np.zeros(M1.shape[0]));K.append(c)
    q=np.zeros(nz+1);q[-1]=1;st=clarabel.DefaultSettings();st.verbose=False;st.time_limit=maxtime;st.tol_gap_abs=st.tol_gap_rel=st.tol_feas=1e-9
    s=clarabel.DefaultSolver(sp.csc_matrix((nz+1,nz+1)),q,sp.vstack(A).tocsc(),np.concatenate(b),K,st).solve();return str(s.status),s.x[-1],np.array(s.x[:-1]),s.solve_time,s.obj_val_dual,max(s.r_prim,s.r_dual)
if __name__=='__main__':
    t0=time.time();S,psd,loc=load(sys.argv[1]);ref=reference(S);zr=np.mean([z for _,_,z,_ in ref],axis=0)*.9+.1*S.osz/S.osz.sum();psd=[rescale(q,zr)[0] for q in psd];L=[]
    for q1,q0 in loc: q0,s=rescale(q0,zr);q1,_=rescale(q1,zr,s);L.append((q1,q0))
    loc=L;print(sys.argv[1],'orbits',S.no,'psd',len(psd),'max',max(q[0] for q in psd),'loc',len(loc),'max',max(q[0][0] for q in loc),f'{time.time()-t0:.0f}s',flush=True)
    from harm import S as SETS,sym,lam
    for g,d,z,ex in ref:
        if not ex: continue
        # control: the true law must be feasible at its true rho, hence solver bound <= true rho
        md,D=SETS[g];ch,La=lam(md,sym(md,D));rt=-min(La[c] for c in ch if any(c))/len(sym(md,D));w=9
        for q in psd: n,i,j,o,v=q;M=np.zeros((n,n));np.add.at(M,(i,j),v*z[o]);w=min(w,np.linalg.eigvalsh(M,UPLO='U')[0])
        for q1,q0 in loc:
            n=q1[0];M=np.zeros((n,n));np.add.at(M,(q1[1],q1[2]),q1[4]*z[q1[3]]);np.add.at(M,(q0[1],q0[2]),rt*d*q0[4]*z[q0[3]]);w=min(w,np.linalg.eigvalsh(M,UPLO='U')[0])
        assert w>-1e-6,(g,w)
        if g in sys.argv[2].split(',') or sys.argv[2]=='all':
            r=solve(S,psd,loc,d,rt+1e-4);print(f'   control {g} d={d:.4f} true rho {rt:.4f}: solver delta at true rho {r[1]:.1e} dual {r[4]:.1e} {r[0]} ({r[3]:.0f}s)',flush=True)
    for d in map(float,sys.argv[3:]):
        lo,hi=d/(1-d)-.02,1.;z=None
        for _ in range(8):
            r=(lo+hi)/2;st,dl,z1,tm,du,re=solve(S,psd,loc,d,r)
            if du>2e-6 and re<1e-6: lo=r;ev=(du,re,st)
            else: hi=r
        print(f'{sys.argv[1]} d={d:.3f}: rho >= {lo:.4f} (up to {hi:.4f}) => T <= {d*math.acos(min(max(lo,0),1))/math.pi:.4f}  [dual {ev[0]:.1e} res {ev[1]:.1e} {ev[2]}] ({time.time()-t0:.0f}s)',flush=True)
