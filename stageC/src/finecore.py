# Compiled kernel of fine.py: halves, a dense bounded dual simplex that restarts after adding rows, cutting planes and SLP polishing.
import numpy as np
from numba import njit,prange
@njit(cache=True)
def halves(M,E,n,lim,out):
    """stationary halves with cost<lim that can be local minima: rows (v,s_1..s_n,theta); returns how many.  Two labels i,j may be fractional together only if
    E_ii/M_i^2+E_jj/M_j^2-2E_ij/(M_i M_j) >= 0 (second-order condition), which discards most faces and never the minimum"""
    al=np.zeros((n,n),np.bool_);no=0;fr=np.zeros(n,np.int64);oth=np.zeros(n,np.int64);A=np.zeros((n+1,n+2));s=np.zeros(n)
    for i in range(n):
        for j in range(n): al[i,j]=i!=j and M[i]>1e-10 and M[j]>1e-10 and E[i,i]*M[j]*M[j]+E[j,j]*M[i]*M[i]-2*E[i,j]*M[i]*M[j]>=-1e-15
    for F in range(1,1<<n):
        f=0;q=0;ok=True;mf=0.0
        for i in range(n):
            if F>>i&1:
                if M[i]<=1e-10: ok=False;break
                for a in range(f):
                    if not al[fr[a],i]: ok=False;break
                if not ok: break
                fr[f]=i;f+=1;mf+=M[i]
            else: oth[q]=i;q+=1
        if not ok: continue
        for B in range(1<<q):
            t=.5
            for a in range(q):
                if B>>a&1: t-=M[oth[a]]
            if t<-1e-12 or t>mf+1e-12: continue
            s[:]=0
            for a in range(q):
                if B>>a&1: s[oth[a]]=1
            if f==1: s[fr[0]]=min(1.,max(0.,t/M[fr[0]]))
            else:
                for a in range(f):
                    g=0.0
                    for b in range(q):
                        if B>>b&1: g+=E[fr[a],oth[b]]
                    for b in range(f): A[a,b]=E[fr[a],fr[b]]
                    A[a,f]=-M[fr[a]];A[a,f+1]=-g;A[f,a]=M[fr[a]]
                A[f,f]=0;A[f,f+1]=t;sing=False
                for i in range(f+1):
                    p=i
                    for j in range(i+1,f+1):
                        if abs(A[j,i])>abs(A[p,i]): p=j
                    if abs(A[p,i])<1e-13: sing=True;break
                    if p!=i:
                        for c in range(f+2): x=A[i,c];A[i,c]=A[p,c];A[p,c]=x
                    for j in range(f+1):
                        if j!=i and A[j,i]!=0:
                            x=A[j,i]/A[i,i]
                            for c in range(i,f+2): A[j,c]-=x*A[i,c]
                if sing: continue
                bad=False
                for a in range(f):
                    x=A[a,f+1]/A[a,a]
                    if not(-1e-10<=x<=1+1e-10): bad=True;break
                    s[fr[a]]=min(1.,max(0.,x))
                if bad: continue
            v=0.0;th=0.0
            for i in range(n):
                g=0.0
                for j in range(n): g+=E[i,j]*s[j]
                v+=g*s[i]
                if i==fr[0]: th=g/M[i]
            v*=.5
            if v<lim and no<len(out):
                out[no,0]=v
                for i in range(n): out[no,i+1]=s[i]
                out[no,n+1]=th;no+=1
    return no
@njit(cache=True)
def solve(nr,n,D,d,x,L,U,B,N,maxit):
    """dual simplex on the dictionary x_B = D x_N + const (dual feasible at the start). 0 optimal, 1 infeasible, 2 trouble"""
    for it in range(maxit):
        i=-1;w=1e-10;up=False
        for k in range(nr):
            v=x[B[k]]
            if L[B[k]]-v>w: w=L[B[k]]-v;i=k;up=True
            elif v-U[B[k]]>w: w=v-U[B[k]];i=k;up=False
        if i<0: return 0
        j=-1;br=1e300;bp=0.0
        for l in range(n):
            q=N[l]
            if U[q]-L[q]<1e-15: continue
            p=D[i,l]
            if abs(p)<1e-10: continue
            low=x[q]-L[q]<=U[q]-x[q]
            if (p>0)==(low==up):
                r=abs(d[l]/p)
                if r<br-1e-13 or (r<br+1e-13 and abs(p)>bp): br=r;j=l;bp=abs(p)
        if j<0: return 1
        p=D[i,j];b=B[i];tg=L[b] if up else U[b];t=(tg-x[b])/p;q=N[j]
        for k in range(nr): x[B[k]]+=D[k,j]*t
        x[q]+=t;x[b]=tg
        for l in range(n): D[i,l]=-D[i,l]/p
        D[i,j]=1/p
        for k in range(nr):
            if k==i: continue
            f=D[k,j]
            if f!=0:
                D[k,j]=0
                for l in range(n): D[k,l]+=f*D[i,l]
        f=d[j];d[j]=0
        for l in range(n): d[l]+=f*D[i,l]
        B[i]=q;N[j]=b
    return 2
@njit(cache=True)
def addrow(nr,n,a,rhs,D,x,L,U,B,N):
    """append a.x <= rhs"""
    v=rhs
    for k in range(n): v-=a[k]*x[k]
    for l in range(n): D[nr,l]=0
    for l in range(n):
        if N[l]<n: D[nr,l]-=a[N[l]]
    for k in range(nr):
        if B[k]<n and a[B[k]]!=0:
            f=a[B[k]]
            for l in range(n): D[nr,l]-=f*D[k,l]
    s=n+nr;x[s]=v;L[s]=0;U[s]=1e30;B[nr]=s
    return nr+1
@njit(cache=True)
def lpstart(c,lo,hi,cap):
    n=len(c);D=np.zeros((cap,n));d=c.copy();x=np.zeros(n+cap);L=np.zeros(n+cap);U=np.zeros(n+cap);B=np.zeros(cap,np.int64);N=np.arange(n)
    for k in range(n): L[k]=lo[k];U[k]=hi[k];x[k]=lo[k] if c[k]>=0 else hi[k]
    return D,d,x,L,U,B,N
# type data T=(r,nf,dim,IR,IM,Fc,Fd,ev,G,g,cau,dis,plen,pcl,al,mind)
@njit(cache=True)
def maps(z,T):
    r,n,dim,IR,IM,Fc,Fd,ev,G,g,cau,dis,plen,pcl,al,mind=T;S=np.eye(n);JM=np.zeros((n,dim));JE=np.zeros((n,n,dim));M=np.zeros(n);E=np.zeros((n,n));aa=np.zeros(r);tt=np.zeros(r)
    for i in range(r,n): tt[Fc[i]]+=z[Fd[i]]
    for c in range(r): aa[c]=max(min(al,tt[c]),1e-4)
    for i in range(r,n): S[i,i]=1/aa[Fc[i]];S[Fc[i],i]=-1/aa[Fc[i]]
    for i in range(n):
        for a in range(n):
            if S[i,a]==0: continue
            JM[i,IM[a]]+=S[i,a];M[i]+=S[i,a]*z[IM[a]]
            for j in range(n):
                for b in range(n):
                    if S[j,b]!=0 and IR[a,b]>=0: q=S[i,a]*S[j,b];JE[i,j,IR[a,b]]+=q;E[i,j]+=q*z[IR[a,b]]
    for c in range(r):
        if tt[c]>1e-4 and tt[c]<al:
            Q=np.zeros((n,n));h=1/aa[c]**2
            for i in range(r,n):
                if Fc[i]==c: Q[i,i]=-h;Q[c,i]=h
            for i in range(n):
                for a in range(n):
                    if Q[i,a]==0: continue
                    v=Q[i,a]*z[IM[a]]
                    for k in range(r,n):
                        if Fc[k]==c: JM[i,Fd[k]]+=v
                    for j in range(n):
                        w=0.0
                        for b in range(n):
                            if S[j,b]!=0 and IR[a,b]>=0: w+=S[j,b]*z[IR[a,b]]
                        w*=Q[i,a]
                        for k in range(r,n):
                            if Fc[k]==c: JE[i,j,Fd[k]]+=w;JE[j,i,Fd[k]]+=w
    return M,E,JM,JE
@njit(cache=True)
def cons(z,T,rlo,rhi,b0,M,E,JM,JE):
    r,n,dim,IR,IM,Fc,Fd,ev,G,g,cau,dis,plen,pcl,al,mind=T;A=np.zeros((3*n+n*(n+1)+2+len(g)+len(cau)+2*len(dis),dim));b=np.zeros(len(A));k=0
    for i in range(n):
        A[k]=-JM[i];b[k]=M[i];k+=1
        for j in range(n): A[k]+=JE[i,j]
        A[k]-=al*JM[i];b[k]=al*M[i]-E[i].sum();k+=1
        if mind:
            for j in range(n): A[k]-=JE[i,j]
            A[k]+=4*b0*JM[i];b[k]=E[i].sum()-4*b0*M[i];k+=1
        for j in range(i,n):
            nz=False
            for q in range(dim):
                if JE[i,j,q]!=0: nz=True;break
            if not nz: continue
            A[k]=-JE[i,j];b[k]=E[i,j];k+=1;h=.5 if i==j else 1.;A[k]=JE[i,j]-h*(M[i]*JM[j]+M[j]*JM[i]);b[k]=h*M[i]*M[j]-E[i,j];k+=1
    ro=np.zeros(dim)
    for c in range(r):
        for d in range(r):
            if IR[c,d]>=0: ro[IR[c,d]]+=1
    v=0.0
    for q in range(dim): v+=ro[q]*z[q]
    A[k]=ro;b[k]=rhi-v;k+=1;A[k]=-ro;b[k]=v-rlo;k+=1
    for a in range(len(g)):
        v=g[a]
        for c in range(r): A[k,c]=G[a,c];v-=G[a,c]*z[c]
        b[k]=v;k+=1
    for a in range(len(cau)):
        e,m,q=cau[a]
        if z[m]>1e-9: h=z[e]/z[m];A[k,e]=2*h;A[k,m]=-h*h;A[k,q]-=1;b[k]=z[q]-h*z[e];k+=1
    for a in range(len(dis)):
        p,q,m,e,f=dis[a];A[k,p]+=1;A[k,q]+=1;A[k,m]-=z[e];A[k,e]-=z[m];b[k]=z[m]*z[e]-z[p]-z[q];k+=1
        A[k,f]+=1;A[k,p]-=z[m]/4;A[k,q]-=z[m]/4;A[k,m]-=(z[p]+z[q])/4;b[k]=z[m]*(z[p]+z[q])/4-z[f];k+=1
    return A[:k],b[:k]
@njit(cache=True)
def emin(z0,c,T,b0,rlo,rhi,box,cuts,buf):
    """min c.z over the slice of K at the mu of z0 (box<0: no trust region, else |dz|<=box*scale).  Returns ok, z"""
    r,n,dim,ev=T[0],T[1],T[2],T[7];ne=len(ev);z=z0.copy();M,E,JM,JE=maps(z,T);A,b=cons(z,T,rlo,rhi,b0,M,E,JM,JE);cap=len(b)+cuts*8+5;lo=np.zeros(ne);hi=np.ones(ne);ce=np.zeros(ne);a=np.zeros(ne)
    for q in range(ne):
        ce[q]=c[ev[q]]+1e-10*(1+.618*q%1);lo[q]=-z[ev[q]]
        if box>=0:
            w=box*scale(z,ev[q],T);lo[q]=max(lo[q],-w);hi[q]=min(hi[q],w)
    D,d,x,L,U,B,N=lpstart(ce,lo,hi,cap);nr=0
    for i in range(len(b)):
        mx=0.0
        for q in range(ne): a[q]=A[i,ev[q]];mx=max(mx,abs(a[q]))
        if mx<1e-14:
            if b[i]<-1e-9: return False,z
            continue
        nr=addrow(nr,ne,a,b[i],D,x,L,U,B,N)
    E1=E.copy()
    for _ in range(cuts):
        if solve(nr,ne,D,d,x,L,U,B,N,400)!=0: return False,z
        for i in range(n):
            for j in range(n):
                v=E[i,j]
                for q in range(ne): v+=JE[i,j,ev[q]]*x[q]
                E1[i,j]=v
        no=halves(M,E1,n,b0-1e-10,buf)
        if no==0:
            for q in range(ne): z[ev[q]]=max(0.,z[ev[q]]+x[q])
            return True,z
        o=np.argsort(buf[:no,0])[:8]
        for h in o:
            v=-b0*(1+1e-9)-1e-12
            for q in range(ne): a[q]=0
            for i in range(n):
                if buf[h,i+1]==0: continue
                for j in range(n):
                    w=.5*buf[h,i+1]*buf[h,j+1]
                    if w!=0:
                        v+=w*E[i,j]
                        for q in range(ne): a[q]-=w*JE[i,j,ev[q]]
            nr=addrow(nr,ne,a,v,D,x,L,U,B,N)
    return False,z
@njit(cache=True)
def scale(z,i,T):
    plen,pcl=T[12],T[13]
    if plen[i]==1: return 1.0
    p=1.0
    for k in range(plen[i]): p*=z[pcl[i,k]]
    return max(p,.02**(plen[i]-1))
@njit(cache=True)
def pvg(z,fac,w,g):
    v=0.0;g[:]=0;L=fac.shape[1]
    for j in range(len(fac)):
        if w[j]==0: continue
        n=0
        while n<L and fac[j,n]>=0: n+=1
        p=w[j]
        for a in range(n): p*=z[fac[j,a]]
        v+=p
        for a in range(n):
            q=w[j]
            for b in range(n):
                if b!=a: q*=z[fac[j,b]]
            g[fac[j,a]]+=q
    return v
@njit(cache=True)
def fw(z,fac,w,T,b0,rlo,rhi,its,buf):
    g=np.zeros(T[2]);v=pvg(z,fac,w,g);g2=g.copy()
    for _ in range(its):
        ok,y=emin(z,g,T,b0,rlo,rhi,-1.,40,buf)
        if not ok or g@(y-z)>-1e-10: break
        imp=False
        for t in (1.,.6,.3,.1):
            x=z+t*(y-z);u=pvg(x,fac,w,g2)
            if u<v-1e-12: imp=True;break
        if not imp: break
        z=x;v=u;g[:]=g2
    return z,v
@njit(cache=True)
def polish(z,fac,w,T,b0,rlo,rhi,its,rad,buf):
    r,n,dim=T[0],T[1],T[2];z,v=fw(z,fac,w,T,b0,rlo,rhi,3,buf);g=np.zeros(dim);g2=np.zeros(dim);a=np.zeros(dim);lo=np.zeros(dim);hi=np.zeros(dim)
    for _ in range(its):
        M,E,JM,JE=maps(z,T);A,b=cons(z,T,rlo,rhi,b0,M,E,JM,JE);no=halves(M,E,n,b0+max(.4*rad,1e-4),buf);o=np.argsort(buf[:no,0])[:60];v=pvg(z,fac,w,g)
        for q in range(dim): h=rad*scale(z,q,T);lo[q]=max(-h,-z[q]);hi[q]=h
        D,d,x,L,U,B,N=lpstart(g,lo,hi,len(b)+len(o)+2);nr=0
        a[:]=0;a[:r]=1;nr=addrow(nr,dim,a,0.,D,x,L,U,B,N);a[:r]=-1;nr=addrow(nr,dim,a,0.,D,x,L,U,B,N)
        for i in range(len(b)): nr=addrow(nr,dim,A[i],max(b[i],0.),D,x,L,U,B,N)
        for h in o:
            a[:]=0
            for i in range(n):
                s=buf[h,i+1]
                if s==0: continue
                for q in range(dim): a[q]+=buf[h,n+1]*s*JM[i,q]
                for j in range(n):
                    y0=.5*s*buf[h,j+1]
                    if y0!=0:
                        for q in range(dim): a[q]-=y0*JE[i,j,q]
            nr=addrow(nr,dim,a,max(buf[h,0]-b0,0.),D,x,L,U,B,N)
        if solve(nr,dim,D,d,x,L,U,B,N,600)!=0: break
        ok=False;t=1.;u=v;y=z
        for k in range(4):
            y=np.maximum(z+t*x[:dim],0);y[:r]/=y[:r].sum();pvg(y,fac,w,g2);f,y=emin(y,g2,T,b0,rlo,rhi,3*rad,40,buf)
            if f:
                u=pvg(y,fac,w,g2)
                if u<v-1e-12: ok=True;break
            t/=3
        if not ok:
            rad/=4
            if rad<1e-6: break
            continue
        dv=v-u;z=y;v=u
        if k==0: rad=min(rad*1.5,.2)
        if dv<1e-8*max(1.,abs(v)) and rad<1e-3: break
    return z,v
@njit(cache=True,parallel=True)
def many(Z,G0,fac,w,T,b0,rlo,rhi,its,rad):
    """for every start: linear objective G0[i] on its slice (feasibility), then polish with P.  Returns points, values (nan = empty slice)"""
    Y=Z.copy();V=np.full(len(Z),np.nan)
    for i in prange(len(Z)):
        buf=np.zeros((3**T[1],T[1]+2));ok,y=emin(Z[i].copy(),G0[i].copy(),T,b0,rlo,rhi,-1.,60,buf)
        if ok:
            if its>0: y,v=polish(y,fac,w,T,b0,rlo,rhi,its,rad,buf)
            else: v=0.
            Y[i]=y;V[i]=v
    return Y,V
@njit(cache=True)
def betas(Z,T):
    out=np.zeros(len(Z));buf=np.zeros((3**T[1],T[1]+2))
    for i in range(len(Z)): M,E,JM,JE=maps(Z[i],T);no=halves(M,E,T[1],1e9,buf);out[i]=buf[:no,0].min() if no else np.inf
    return out
