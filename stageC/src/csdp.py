# CSDP back end: certificate side.  min lam s.t. for every H: beta_H + sum <Q,M_H> + sum mu_j c_j(H) + sum nu_e E_e(H) <= lam
import subprocess, os, numpy as np, scipy.sparse as sp, tempfile
def solve_csdp(D,lin,eq,delta=1e-6,tmp='/tmp/claude-0/s/191462983239/scratchpad',threads=4,keep=None,axtol=1e-8,gap=1e-7,scale=20.0):
    """lin: csr (rows >=0 on y), eq: csr (rows ==0 on y). returns bound,y,(mu,nu,Q)"""
    m=D['m']; blocks=[];ent=[]  # one constraint per H: sum_blocks <X, A_H> - lam + slack = -beta_H ; maximise -lam
    psd=D['psd']; nb=len(psd); sizes=[n for k,n,t in psd]
    nl=lin.shape[0]; ne=eq.shape[0]; dl=nl+2*ne+m+2
    sizes.append(-dl); f=tempfile.mktemp(dir=tmp)
    rows=[]
    for bi,(k,n,t) in enumerate(psd):
        i,j,h,v=t.T; mx=v.max(); rows.append(np.c_[h+1,np.full(len(h),bi+1),i+1,j+1,v/mx])
    L=lin.tocoo(); rows.append(np.c_[L.col+1,np.full(L.nnz,nb+1),L.row+1,L.row+1,L.data])
    E=eq.tocoo(); 
    rows.append(np.c_[E.col+1,np.full(E.nnz,nb+1),nl+E.row+1,nl+E.row+1,E.data]); rows.append(np.c_[E.col+1,np.full(E.nnz,nb+1),nl+ne+E.row+1,nl+ne+E.row+1,-E.data])
    a=np.arange(m); rows.append(np.c_[a+1,np.full(m,nb+1),nl+2*ne+a+1,nl+2*ne+a+1,np.ones(m)]) # slack
    rows.append(np.c_[a+1,np.full(m,nb+1),np.full(m,dl-1),np.full(m,dl-1),-np.ones(m)]) # lam
    rows=np.vstack(rows); o=np.lexsort((rows[:,3],rows[:,2],rows[:,1],rows[:,0])); rows=rows[o]
    c0=[(0,nb+1,dl-1,dl-1,-1.0)]+[(0,nb+1,nl+i+1,nl+i+1,-delta) for i in range(2*ne)]+[(0,nb+1,dl,dl,-1.0)]
    with open(f,'w') as fo:
        fo.write(f'{m}\n{nb+1}\n'+' '.join(map(str,sizes))+'\n'+' '.join(repr(float(-x*scale)) for x in D['beta'])+'\n')
        for r in c0: fo.write('%d %d %d %d %.17g\n'%r)
        np.savetxt(fo,rows,fmt='%d %d %d %d %.17g')
    # constant dummy entry dl keeps a nonempty column
    par=os.path.join(tmp,'param.csdp'); open(par,'w').write(f'axtol={axtol}\natytol=1.0e-8\nobjtol={gap}\npinftol=1.0e8\ndinftol=1.0e8\nmaxiter=100\nminstepfrac=0.90\nmaxstepfrac=0.97\nminstepp=1.0e-8\nminstepd=1.0e-8\nusexzgap=1\ntweakgap=0\naffine=0\nprintlevel=0\nperturbobj=1\nfastmode=0\n')
    env=dict(os.environ,OMP_NUM_THREADS=str(threads),OPENBLAS_NUM_THREADS=str(threads))
    r=subprocess.run(['/usr/bin/csdp',f,f+'.sol'],cwd=tmp,env=env,capture_output=True,text=True)
    msg=r.stdout.strip().split('\n')
    if not os.path.exists(f+'.sol'): print(r.stdout,r.stderr); raise SystemExit('csdp failed')
    with open(f+'.sol') as fi:
        y=np.array(fi.readline().split(),float); X=np.loadtxt(fi) if keep else None
    os.unlink(f); os.unlink(f+'.sol')
    # CSDP minimises a^T y ; our distribution is -? : dual: sum y_H A_H - C = Z >=0
    y=np.abs(y); s=y.sum(); y=y/s
    return float(D['beta']@y),y,(X,r.returncode,msg)
