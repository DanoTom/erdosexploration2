"""hi3.py lift2.txt out < binary : helper of vegalift (search side, not trusted). LP over the columns of the cell plus squares, warm start; near the value 1/50 it adds
squares that vanish exactly on the tight points (face.py) and solves again. Output (binary doubles): status, t, dual vector, number of squares, squares."""
import sys, os, time, numpy as np, highspy
from scipy.sparse import csc_matrix
import face
K,P=face.K,face.P; b=sys.stdin.buffer.read(); R,n,nb=(int(x) for x in np.frombuffer(b[:24],np.int64)); bas=np.frombuffer(b[24:24+8*nb],np.int64); D=np.frombuffer(b[24+8*nb:],float).reshape(n,R)

if os.environ.get('HIDUMP') and not os.path.exists(os.environ['HIDUMP']): open(os.environ['HIDUMP'],'wb').write(b)
# column generation: start with the basis and every column that is not a product (the products are the last ones), then price
full=D; nz=D[:,-1]!=0; act=np.zeros(n,bool); act[0]=True; act[bas]=True; act|=nz; act[:min(n,int(np.nonzero(nz)[0].max())+400)]=True; cid=list(np.nonzero(act)[0]); where={j:i for i,j in enumerate(cid)}; bas=[where[j] for j in bas]; D=full[cid]; n=len(cid); nsq=[]
A=csc_matrix(D.T); inf=highspy.kHighsInf; N=R-1; B0=1/50; t0=time.time(); LIM=45.
h=highspy.Highs()
for o,v in dict(output_flag=False,threads=1,primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10,time_limit=60.,solver="simplex",presolve="off",simplex_strategy=int(os.environ.get("STRAT","4"))).items(): h.setOptionValue(o,v)
lp=highspy.HighsLp(); lp.num_col_=n; lp.num_row_=R; lp.col_cost_=np.eye(1,n)[0]; lo=np.zeros(n); lo[0]=-inf; lp.col_lower_=lo; lp.col_upper_=np.full(n,inf); rhs=np.zeros(R); rhs[-1]=1; lp.row_lower_=rhs; lp.row_upper_=rhs
lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_=A.indptr; lp.a_matrix_.index_=A.indices; lp.a_matrix_.value_=A.data; h.passModel(lp)
S=highspy.HighsBasisStatus; B=highspy.HighsBasis(); cs=[S.kLower]*n; cs[0]=S.kZero
for j in bas: cs[j]=S.kBasic
B.col_status=cs; B.row_status=[S.kLower]*R; B.valid=True; h.setBasis(B)
idx=[(i,j) for i in range(K) for j in range(i,K)]; I0=np.array([i for i,j in idx]); J0=np.array([j for i,j in idx]); two=np.where(I0==J0,1.,2.)
kind=[]; hist=[]; sq=[]; ans=None; best=None; rounds=0; last=None; info=""
def Ymat(d): Y=np.zeros((K,K)); y=d[:N]; Y[I0,J0]=y; Y[J0,I0]=y; return Y
N0=None
while True:
    h.run()
    if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
        if ans is None:
            h.clearSolver(); h.setOptionValue("presolve","on"); h.run()
        if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: break
        h.setOptionValue("presolve","off")
    s=h.getSolution(); t=h.getInfo().objective_function_value; d=np.array(s.row_dual); x=np.array(s.col_value)
    rc=-(full@d); rc[0]=0; rc[act]=0; bad=np.nonzero(rc<-1e-10)[0]
    if len(bad):
        for j in bad[np.argsort(rc[bad])[:300]]: act[j]=True; q=np.nonzero(full[j])[0].astype(np.int32); h.addCol(0.,0.,inf,len(q),q,full[j][q]); kind.append(None)
        if time.time()-t0<LIM: continue
    ans=(t,d)
    if t<=B0+2e-15 or t>B0+1e-5 or time.time()-t0>LIM or rounds>=150: break
    hist.append(t-B0)
    if len(hist)>12 and hist[-1]>0.6*hist[-13]: info+=' slow'; break
    Y=Ymat(d)
    if N0 is None or rounds%10==0:
        ev,U=np.linalg.eigh(Y); v=U[:,-1]; om=5*v/v[:14].sum(); r=face.identify(om)
        if r is None:
            if N0 is None: info="no type"; break
        elif N0 is None or r[2]!=typ:
            typ=r[2]; NN=np.array(face.span(r[2],r[1]),dtype=object); Nf=NN.astype(float); nr=np.sqrt((Nf**2).sum(1)); Nn=Nf/nr[:,None]; N0=1; info="type %s span %d"%(typ,K-len(NN))
    e,W=np.linalg.eigh(Nn@Y@Nn.T); add=[]
    for i in range(len(e)):
        if e[i]<-1e-15 or (i==0 and e[0]<0):
            c=W[:,i]/nr; c=c/np.abs(c).max(); l=[int(sum(int(round(64*a))*int(q) for a,q in zip(c,NN[:,j]))) for j in range(K)]; g=int(np.gcd.reduce([abs(a) for a in l])) or 1; l=[a//g for a in l]
            f=np.array(l,float); f/=np.sqrt((f*f).sum())
            if f@Y@f<0 and l not in sq: add.append((l,-f[I0]*f[J0]*two))
    if not add: info+=" psd"; break
    for l,c in add: sq.append(l); kind.append(l); h.addCol(0.,0.,inf,R,np.arange(R,dtype=np.int32),np.append(c,0.))
    rounds+=1
if ans:
    t,d=ans; xs=list(x[n:])+[1.]*(len(kind)-len(x)+n); used=[l for l,v in zip(kind,xs) if l is not None and v>0]
    np.array([1.,t]+list(d)+[len(used)]+[float(a) for l in used for a in l]).tofile(sys.argv[2])
else: np.array([0.,0.]+[0.]*R+[0]).tofile(sys.argv[2])
print("  hi3: rounds %d squares %d used %d t-1/50 %.3g %s %.1fs"%(rounds,len(sq),len(used) if ans else -1,(ans[0]-B0) if ans else 9,info,time.time()-t0),file=sys.stderr if len(sys.argv)<5 else open(sys.argv[4],'a'))
