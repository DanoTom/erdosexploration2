# Structured primal-dual interior point method (Nesterov-Todd, Mehrotra).
#   min c.u   s.t.  A y + B u = b,  M_b(y) >= 0 (PSD),  y >= 0,  u >= 0
import numpy as np, scipy.linalg as sl, scipy.sparse as sp
class Blocks:
    def __init__(s,psd,m):
        s.m=m;s.b=[]
        for k,n,t in psd:
            hs=np.unique(t[:,2]);pos=np.zeros(m,int);pos[hs]=np.arange(len(hs));X=np.zeros((len(hs),n,n));sc=np.abs(t[:,3]).max(); q=pos[t[:,2]]
            X[q,t[:,0],t[:,1]]=t[:,3]/sc;X[q,t[:,1],t[:,0]]=t[:,3]/sc; s.b.append((n,hs,X,sc))
def maxstep(v,dv):
    q=dv<0; return min(1e3,(-v[q]/dv[q]).min()) if q.any() else 1e3
def solve(BL,A,B,b,c,tol=1e-8,maxit=60,verbose=False,C=None,struct=None,rel=0.0,prox=None,gaptol=0.0):
    # prox=(t,lc): the dual objective gets -(t/2)|lam-lc|^2 on the first len(lc) rows (proximal bundle step); gaptol: absolute gap to stop at
    # struct: list of (r0,r1,c0,c1), the only nonzero dense blocks of B; the remaining columns of B are +-identity slacks given by index
    # rel: stop when gap <= rel*|dual objective| (the dual point is feasible at every iteration, so it can be used as a certificate)
    # C: optional rows with C y >= 0 (besides y >= 0)
    m=A.shape[1]; C=(sp.identity(m) if C is None else sp.vstack([sp.identity(m),sp.csr_matrix(C)])).tocsr();CT=C.T.tocsr(); nt=C.shape[0];p=A.shape[0];nu=B.shape[1]; blk=BL.b; nb=len(blk); deg=nt+nu+sum(n for n,_,_,_ in blk)
    if struct is None: Bm=lambda v:B@v; Bt=lambda v:B.T@v
    else:
        n0,nr=struct[1:]
        def Bm(v):
            r=np.zeros(p)
            for r0,r1,c0,c1 in struct[0]: r[r0:r1]+=B[r0:r1,c0:c1]@v[c0:c1]
            r[:nr]+=v[n0:n0+nr]-v[n0+nr:n0+2*nr]; return r
        def Bt(v):
            r=np.zeros(nu)
            for r0,r1,c0,c1 in struct[0]: r[c0:c1]=v[r0:r1]@B[r0:r1,c0:c1]
            r[n0:n0+nr]=v[:nr];r[n0+nr:n0+2*nr]=-v[:nr]; return r
    px=np.zeros(p);lc=np.zeros(p)
    if prox is not None: px[:len(prox[1])]=prox[0];lc[:len(prox[1])]=prox[1]
    y=np.ones(m)/m; t=np.ones(nt)*.1; zt=np.ones(nt); u=np.ones(nu)*.1; zu=np.ones(nu); lam=np.zeros(p)
    S=[np.eye(n)*.1 for n,_,_,_ in blk]; Z=[np.eye(n) for n,_,_,_ in blk]; st='maxit'
    for it in range(maxit):
        My=[np.tensordot(y[h],X,1) for n,h,X,_ in blk]
        rp=b-A@y-Bm(u)-px*(lam-lc); rS=[My[i]-S[i] for i in range(nb)]; rt=C@y-t; rdu=c-Bt(lam)-zu; rdy=-A.T@lam-CT@zt
        for i,(n,h,X,_) in enumerate(blk): rdy[h]-=np.tensordot(X,Z[i],2)
        gap=(t@zt+u@zu+sum((S[i]*Z[i]).sum() for i in range(nb))); mu=gap/deg; pobj=c@u; dobj=b@lam
        pr=max(np.abs(rp).max(),np.abs(rt).max(),max(np.abs(r).max() for r in rS)); dr=max(np.abs(rdu).max(),np.abs(rdy).max())
        if verbose: print(it,f'{pobj:.6e} {dobj:.6e} gap {gap:.1e} pr {pr:.1e} dr {dr:.1e}')
        if (gap<tol and pr<tol*10 and dr<1e-7) or (rel and gap<rel*dobj and pr<1e-3*dobj and dr<1e-9) or (gaptol and gap<gaptol and pr<10*gaptol and dr<1e-9): st='ok';break
        # scalings
        Gi=[];La=[];Mt=[]; H=np.zeros((m,m))
        try:
            for i,(n,h,X,_) in enumerate(blk):
                L=np.linalg.cholesky(S[i]);R=np.linalg.cholesky(Z[i]);U,l,Vt=np.linalg.svd(R.T@L); Li=sl.solve_triangular(L,np.eye(n),lower=True); gi=(np.sqrt(l)[:,None]*Vt)@Li  # G^{-1}=Lam^{1/2} V^T L^{-1}
                Gi.append(gi);La.append(l); T=(gi@X@gi.T).reshape(len(h),-1); Mt.append(T); H[np.ix_(h,h)]+=T@T.T
        except np.linalg.LinAlgError: st='numerical';break
        dt_=zt/t; H+=(CT@sp.diags(dt_)@C).toarray(); du_=u/zu
        try: cH=sl.cho_factor(H+np.eye(m)*1e-13*np.trace(H)/m)
        except np.linalg.LinAlgError: st='numerical';break
        HA=sl.cho_solve(cH,A.T); K=A@HA
        if struct is None: K+=(B*du_)@B.T
        else:
            for r0,r1,c0,c1 in struct[0]: Q=B[r0:r1,c0:c1]*np.sqrt(du_[c0:c1]); K[r0:r1,r0:r1]+=Q@Q.T
            n0,nr=struct[1:]; k=np.arange(nr); K[k,k]+=du_[n0:n0+nr]+du_[n0+nr:n0+2*nr]
        K[np.arange(p),np.arange(p)]+=px
        try: cK=sl.cho_factor(K+np.eye(p)*1e-14*np.trace(K)/p)
        except np.linalg.LinAlgError: st='numerical';break
        GrS=[Gi[i]@rS[i]@Gi[i].T for i in range(nb)]
        def direction(Rc,ct,cu):
            # dZ~ = Rc - dS~ ; dS~ = Mt dy + GrS ; dzt = ct/t - dt_*(dy+rt) ; dzu = cu/u - du/du_
            g=rdy+CT@(dt_*rt-ct/t)
            for i,(n,h,X,_) in enumerate(blk): g[h]-=Mt[i]@(Rc[i]-GrS[i]).ravel()
            # A^T dl - H dy = g ; du = du_*(B^T dl - rdu + cu/u)
            r1=rp+A@sl.cho_solve(cH,g)-Bm(du_*(cu/u-rdu)); dl=sl.cho_solve(cK,r1); dl+=sl.cho_solve(cK,r1-K@dl)
            r2=A.T@dl-g; dy=sl.cho_solve(cH,r2); dy+=sl.cho_solve(cH,r2-H@dy); du=du_*(Bt(dl)-rdu+cu/u); dt=C@dy+rt; dzt=ct/t-dt_*dt; dzu=cu/u-du/du_
            dS=[(dy[h]@Mt[i]).reshape(n,n)+GrS[i] for i,(n,h,X,_) in enumerate(blk)]; dZ=[Rc[i]-dS[i] for i in range(nb)]
            return dy,du,dl,dt,dzt,dzu,dS,dZ
        def steps(dt,dzt,du,dzu,dS,dZ):
            ap=min(maxstep(t,dt),maxstep(u,du));ad=min(maxstep(zt,dzt),maxstep(zu,dzu))
            for i in range(nb):
                q=1/np.sqrt(La[i]); W=q[:,None]*q
                e=np.linalg.eigvalsh(W*dS[i])[0]; ap=min(ap,-1/e if e<0 else 1e3); e=np.linalg.eigvalsh(W*dZ[i])[0]; ad=min(ad,-1/e if e<0 else 1e3)
            return ap,ad
        d=direction([-np.diag(l) for l in La],-t*zt,-u*zu); ap,ad=steps(d[3],d[4],d[1],d[5],d[6],d[7]); ap,ad=min(1,ap),min(1,ad)
        g2=(t+ap*d[3])@(zt+ad*d[4])+(u+ap*d[1])@(zu+ad*d[5])+sum(((np.diag(La[i])+ap*d[6][i])*(np.diag(La[i])+ad*d[7][i])).sum() for i in range(nb)); sig=min(1,max(1e-6,(g2/gap)**3))
        Rc=[]
        for i in range(nb):
            l=La[i];c2=d[6][i]@d[7][i];c2=(c2+c2.T)/2; Rc.append(2*(np.diag(sig*mu-l*l)-c2)/(l[:,None]+l))
        d=direction(Rc,sig*mu-t*zt-d[3]*d[4],sig*mu-u*zu-d[1]*d[5]); ap,ad=steps(d[3],d[4],d[1],d[5],d[6],d[7]); ap,ad=min(1,.95*ap),min(1,.95*ad)
        if max(ap,ad)<1e-6: st='stalled';break
        y+=ap*d[0];u+=ap*d[1];t+=ap*d[3]; lam+=ad*d[2];zt+=ad*d[4];zu+=ad*d[5]
        for i in range(nb):
            G=np.linalg.inv(Gi[i]); S[i]=S[i]+ap*(G@d[6][i]@G.T); S[i]=(S[i]+S[i].T)/2; Z[i]=Z[i]+ad*(Gi[i].T@d[7][i]@Gi[i]); Z[i]=(Z[i]+Z[i].T)/2
    return dict(obj=c@u,dobj=b@lam,y=y,u=u,lam=lam,Z=Z,zt=zt,status=st,it=it,pr=pr,dr=dr,gap=gap)
