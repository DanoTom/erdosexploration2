#include <sstream>
// cellsearch.cpp -- SEARCH program (floating point). Produces candidate certificates;
// nothing here is trusted: every leaf is re-derived exactly by exactify.py and checked by verify_cells.py.
//
// Problem: F triangle-free on k vertices, weights w>=0. Show that on the cone
//    C = { w>=0 : (2/5)s - w(I) >= 0 for all maximal independent I },  s = sum w,
// some feasible half costs <= s^2/50.  C is cut into polyhedral cells. On a cell with linear forms g_a>=0
// a leaf certificate is the identity
//    s^2/50 - sum_j L_j Q_j(w) = sum c_ab g_a g_b + sum d_m (l_m.w)^2 + (nonneg. coefficients),  L_j,c,d>=0, sum L_j=1
// where Q_j(w)=E(f_j(w)) and f_j is a half that is feasible on the whole cell:
//    f=w/2 (T=-1), or f = w on T, s/2-w(T) on p, 0 elsewhere (valid iff w(T)<=s/2<=w(T+p) on the cell).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <map>
#include <set>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <memory>
using namespace std;
typedef vector<double> V;
static int k,N,R; static unsigned nb[20]; static double Ad[20][20];
static int idx[20][20]; static const double B0=0.02;
static mt19937_64 rng(128);
struct Form{ V c; vector<long long> z; double nrm; }; // integer form z, normalised doubles c=z/nrm
static Form mk(const vector<long long>&z){Form f;f.z=z;f.nrm=0;for(auto x:z)f.nrm+=double(x)*x;f.nrm=sqrt(f.nrm);if(f.nrm==0)f.nrm=1;f.c.resize(z.size());for(size_t i=0;i<z.size();i++)f.c[i]=z[i]/f.nrm;return f;}

// ---------- small LP: maximise c.w over {sum w=1, g_a(w)>=0} by simplex on   tau*1 - sum mu_a g_a = c  ----------
struct SmallLP{ // returns max; +inf never (w>=0 included); infeasible -> -inf
  static double solve(const vector<Form>&G,const V&c,vector<int>*basout=nullptr){
    int m=G.size(); // columns: tau (coef 1 vector), -g_a ; rows k ; initial basis: tau + slacks -w_v except argmax
    vector<double> Bi(k*k,0.0); vector<int> bas(k); V x(k);
    int am=0; for(int i=1;i<k;i++) if(c[i]>c[am]) am=i;
    // tau = c[am], mu_v = tau-c[v]
    // basis matrix columns: row am -> tau; others -> -w_v (form v = coordinate v, normalised)
    for(int i=0;i<k;i++){ if(i==am){bas[i]=-1; Bi[i*k+am]=1;} else {bas[i]=i; Bi[i*k+am]=1; Bi[i*k+i]=-1;} }
    V pert(k); for(int i=0;i<k;i++) pert[i]=c[i]-1e-10*(1+((i*7919)%13)/13.0)*(i!=am);
    for(int i=0;i<k;i++){x[i]=0;for(int j=0;j<k;j++)x[i]+=Bi[i*k+j]*pert[j];}
    int ti=am;
    for(int it=0;it<2000;it++){
      const double*y=&Bi[ti*k]; int e=-1; double best=-1e-9;
      for(int a=0;a<m;a++){ double s=0; for(int j=0;j<k;j++) s+=y[j]*G[a].c[j]; if(s<best){best=s;e=a;} }
      if(e<0) { if(basout)*basout=bas; double v=0; for(int j=0;j<k;j++) v+=y[j]*c[j]; return v; }
      V d(k); for(int i=0;i<k;i++){double s=0;for(int j=0;j<k;j++)s-=Bi[i*k+j]*G[e].c[j];d[i]=s;}
      int r=-1; double th=1e300; for(int i=0;i<k;i++) if(i!=ti&&d[i]>1e-9){double q=max(0.0,x[i])/d[i]; if(q<th-1e-15||(q<th+1e-15&&r>=0&&d[i]>d[r])){th=q;r=i;}}
      if(r<0) return -INFINITY;
      double pv=d[r]; for(int j=0;j<k;j++)Bi[r*k+j]/=pv; x[r]/=pv;
      for(int i=0;i<k;i++)if(i!=r&&d[i]!=0){double f=d[i];for(int j=0;j<k;j++)Bi[i*k+j]-=f*Bi[r*k+j];x[i]-=f*x[r];}
      bas[r]=e;
      if(x[ti]<-10) return -INFINITY;
    }
    fprintf(stderr,"smallLP itlimit\n"); return INFINITY;
  }
};

struct Col{ int type; int a,b; vector<int> l; }; // type 0: t ; 1: product g_a g_b ; 2: strategy (a=T,b=p) ; 3: square l
struct Cell{ bool fresh=false; vector<Form> G; vector<Col> bas; vector<double> Bi; V x; int depth; vector<pair<int,int>> strats; vector<vector<int>> sq; string path; };

static void colvec(const Cell&C,const Col&c,V&v){
  v.assign(R,0.0);
  if(c.type==0){ for(int i=0;i<k;i++)for(int j=i;j<k;j++) v[idx[i][j]]=(i==j)?1:2; }
  else if(c.type==1){ const V&p=C.G[c.a].c,&q=C.G[c.b].c; for(int i=0;i<k;i++){ v[idx[i][i]]=-p[i]*q[i]; for(int j=i+1;j<k;j++) v[idx[i][j]]=-(p[i]*q[j]+p[j]*q[i]); } }
  else if(c.type==2){
    int T=c.a,p=c.b; v[N]=1;
    if(T<0){ for(int i=0;i<k;i++)for(int j=i+1;j<k;j++) if(nb[i]>>j&1) v[idx[i][j]]=-0.25; }
    else{
      for(int i=0;i<k;i++)if(T>>i&1)for(int j=i+1;j<k;j++)if((T>>j&1)&&(nb[i]>>j&1)) v[idx[i][j]]-=1;
      for(int u=0;u<k;u++) if((T>>u&1)&&(nb[p]>>u&1)) for(int j=0;j<k;j++) v[idx[u][j]]-= 0.5-((T>>j)&1);
    }
  } else { for(int i=0;i<k;i++)for(int j=i;j<k;j++) v[idx[i][j]]=-(double)c.l[i]*c.l[j]*((i==j)?1:2)/1024.0; }
}
static V pertb;
static void refactor(Cell&C){ // recompute inverse by Gauss-Jordan with partial pivoting
  vector<double> M(R*R),I(R*R,0.0); V v;
  for(int j=0;j<R;j++){colvec(C,C.bas[j],v);for(int i=0;i<R;i++)M[i*R+j]=v[i];}
  for(int i=0;i<R;i++)I[i*R+i]=1;
  // solve M * X = I, X rows correspond to basis position
  for(int c=0;c<R;c++){ int p=c; for(int i=c+1;i<R;i++) if(fabs(M[i*R+c])>fabs(M[p*R+c]))p=i;
    if(fabs(M[p*R+c])<1e-13){fprintf(stderr,"singular basis\n");return;}
    if(p!=c){for(int j=0;j<R;j++){swap(M[p*R+j],M[c*R+j]);swap(I[p*R+j],I[c*R+j]);}}
    double f=1/M[c*R+c]; for(int j=0;j<R;j++){M[c*R+j]*=f;I[c*R+j]*=f;}
    for(int i=0;i<R;i++)if(i!=c&&M[i*R+c]!=0){double g=M[i*R+c];for(int j=c;j<R;j++)M[i*R+j]-=g*M[c*R+j];for(int j=0;j<R;j++)I[i*R+j]-=g*I[c*R+j];}
  }
  C.Bi=I; C.x.assign(R,0.0); for(int i=0;i<R;i++)for(int j=0;j<R;j++)C.x[i]+=C.Bi[i*R+j]*pertb[j];
}
static long long pivots=0; static long nrep=0;
// returns false if unbounded (cell empty / certificate with t arbitrarily small)
static bool pivot(Cell&C,const Col&c,int ti,bool&stalled){
  static thread_local V v,d; colvec(C,c,v); d.assign(R,0.0);
  for(int i=0;i<R;i++){double s=0;const double*b=&C.Bi[i*R];for(int j=0;j<R;j++)s+=b[j]*v[j];d[i]=s;}
  int r=-1;double th=1e300; for(int i=0;i<R;i++)if(i!=ti&&d[i]>1e-9){double q=max(0.0,C.x[i])/d[i];if(q<th*(1-1e-12)-1e-18||(q<=th*(1+1e-12)+1e-18&&r>=0&&d[i]>d[r])){th=q;r=i;}}
  if(r<0) return false;
  double pv=d[r]; double*br=&C.Bi[r*R]; for(int j=0;j<R;j++)br[j]/=pv; C.x[r]/=pv;
  for(int i=0;i<R;i++)if(i!=r&&fabs(d[i])>1e-15){double f=d[i];double*bi=&C.Bi[i*R];for(int j=0;j<R;j++)bi[j]-=f*br[j];C.x[i]-=f*C.x[r];}
  C.bas[r]=c; pivots++; return true;
}
static int tpos(const Cell&C){for(int i=0;i<R;i++)if(C.bas[i].type==0)return i;return -1;}
struct YInfo{ double Y[20][20]; double y[20]; double tau; };
static void getY(const Cell&C,int ti,YInfo&I){ const double*y=&C.Bi[ti*R]; for(int i=0;i<k;i++)for(int j=i;j<k;j++)I.Y[i][j]=I.Y[j][i]=y[idx[i][j]]; I.tau=y[N]; for(int i=0;i<k;i++){I.y[i]=0;for(int j=0;j<k;j++)I.y[i]+=I.Y[i][j];} }

static int envi(const char*n,int d){const char*e=getenv(n);return e?atoi(e):d;}
static int SB=envi("SB",20),SBPOOL=envi("SBPOOL",40),SBPIV=envi("SBPIV",100),SBLOOK=envi("SBLOOK",5);
static double TARGET=0.02-2e-6, SLACKT=getenv("SLACKT")?atof(getenv("SLACKT")):0.0198;
// simplex over products/strategies/squares ; returns status 0 optimal, 1 reached target, 2 unbounded, 3 iteration limit
static int simplex(Cell&C,int maxit){
  int since=0; bool st=false; int m=C.G.size(); vector<double> GY(m*k); YInfo I; int ti=tpos(C);
  for(int it=0;it<maxit;it++){
    if(C.x[ti]<TARGET) return 1;
    getY(C,ti,I);
    for(int a=0;a<m;a++)for(int j=0;j<k;j++){double s=0;for(int i=0;i<k;i++)s+=C.G[a].c[i]*I.Y[i][j];GY[a*k+j]=s;}
    double best=-1e-8; Col c; c.type=-1;
    for(int a=0;a<m;a++)for(int b=a;b<m;b++){double s=0;const double*g=&GY[a*k];const double*h=C.G[b].c.data();for(int j=0;j<k;j++)s+=g[j]*h[j]; if(s<best){best=s;c.type=1;c.a=a;c.b=b;}}
    for(auto&sp:C.strats){ Col z;z.type=2;z.a=sp.first;z.b=sp.second; static V v; colvec(C,z,v); const double*y=&C.Bi[ti*R]; double s=0;for(int j=0;j<R;j++)s-=y[j]*v[j]; if(s*3<best){best=s*3;c=z;} }
    for(size_t q=0;q<C.sq.size();q++){ double s=0; auto&l=C.sq[q]; for(int i=0;i<k;i++){double u=0;for(int j=0;j<k;j++)u+=I.Y[i][j]*l[j];s+=u*l[i];} s/=1024.0; if(s<best){best=s;c.type=3;c.l=l;} }
    if(c.type<0) return 0;
    if(!pivot(C,c,ti,st)) return 2;
    if(++since>=150){refactor(C);since=0;}
  }
  return 3;
}
// Dual simplex on the UNPERTURBED right-hand side b=e_N, started from an optimal (dual feasible) basis.
// Returns true when every basic value (except the free t) is >= -1e-12.
static bool repair(Cell&C); static int simplex(Cell&C,int maxit);
static bool repair(Cell&C){
  int m=C.G.size(); vector<double> GY(m*k),GZ(m*k); YInfo I; static V v;
  for(int it=0;it<150;it++){
    if(it%20==0) refactor(C);
    int ti=tpos(C),r=-1; double mn=-1e-12; for(int i=0;i<R;i++)if(i!=ti&&C.Bi[i*R+N]<mn){mn=C.Bi[i*R+N];r=i;}
    if(r<0){refactor(C);for(int i=0;i<R;i++)if(i!=tpos(C)&&C.Bi[i*R+N]<-1e-11)return false;return true;}
    getY(C,ti,I); double Z[20][20]; const double*z=&C.Bi[r*R]; for(int i=0;i<k;i++)for(int j=i;j<k;j++)Z[i][j]=Z[j][i]=z[idx[i][j]];
    for(int a=0;a<m;a++)for(int j=0;j<k;j++){double s=0,q=0;for(int i=0;i<k;i++){s+=C.G[a].c[i]*I.Y[i][j];q+=C.G[a].c[i]*Z[i][j];}GY[a*k+j]=s;GZ[a*k+j]=q;}
    double best=1e300,bal=0; Col c; c.type=-1; auto tr=[&](double rc,double al,Col&q){ if(al>-1e-9)return; double t=max(rc,0.0)/-al; if(t<best-1e-12||(t<best+1e-12&&-al>bal)){best=min(best,t);bal=-al;c=q;} };
    for(int a=0;a<m;a++)for(int b=a;b<m;b++){double s=0,q=0;const double*h=C.G[b].c.data();for(int j=0;j<k;j++){s+=GY[a*k+j]*h[j];q+=GZ[a*k+j]*h[j];} Col u;u.type=1;u.a=a;u.b=b; tr(s,-q,u);}
    for(auto&sp:C.strats){Col u;u.type=2;u.a=sp.first;u.b=sp.second;colvec(C,u,v);double s=0,q=0;for(int j=0;j<R;j++){s-=C.Bi[ti*R+j]*v[j];q+=z[j]*v[j];}tr(s,q,u);}
    for(auto&l:C.sq){Col u;u.type=3;u.l=l;colvec(C,u,v);double s=0,q=0;for(int j=0;j<R;j++){s-=C.Bi[ti*R+j]*v[j];q+=z[j]*v[j];}tr(s,q,u);}
    if(c.type<0) return false;
    V d(R); colvec(C,c,v); for(int i=0;i<R;i++){double s=0;for(int j=0;j<R;j++)s+=C.Bi[i*R+j]*v[j];d[i]=s;}
    double pv=d[r]; if(fabs(pv)<1e-10) return false; double*br=&C.Bi[r*R]; for(int j=0;j<R;j++)br[j]/=pv;
    for(int i=0;i<R;i++)if(i!=r&&d[i]!=0){double f=d[i];double*bi=&C.Bi[i*R];for(int j=0;j<R;j++)bi[j]-=f*br[j];}
    C.bas[r]=c; pivots++;
  }
  return false;
}
static double maxform(const Cell&C,const vector<long long>&z){ V c(k); for(int i=0;i<k;i++)c[i]=z[i]; return SmallLP::solve(C.G,c); }
static vector<long long> hT(unsigned T){vector<long long>z(k);for(int i=0;i<k;i++)z[i]=2*(long long)((T>>i)&1)-1;return z;} // 2w(T)-s
static vector<long long> neg(vector<long long>z){for(auto&x:z)x=-x;return z;}

struct Cand{double v;int T,p;};
static void rankS(const YInfo&I,double lim,vector<Cand>&out,double*wbar){
  int F=1<<k; static vector<double> e,w,M; e.resize(F);w.resize(F);M.resize((size_t)F*k);
  double s=0; for(int i=0;i<k;i++){wbar[i]=max(0.0,I.y[i]);s+=wbar[i];} for(int i=0;i<k;i++)wbar[i]/=s;
  e[0]=0;w[0]=0;for(int j=0;j<k;j++)M[j]=0; out.clear();
  for(int T=0;T<F;T++){
    if(T){int v=__builtin_ctz(T);int S=T&(T-1); w[T]=w[S]+wbar[v]; double q=0; unsigned x=S&nb[v]; while(x){int u=__builtin_ctz(x);x&=x-1;q+=I.Y[u][v];} e[T]=e[S]+q; double*a=&M[(size_t)T*k];double*b=&M[(size_t)S*k];for(int j=0;j<k;j++)a[j]=b[j]+I.Y[v][j];}
    if(w[T]>0.5+1e-9) continue;
    if(e[T]>lim+0.02) continue;
    double*a=&M[(size_t)T*k];
    for(int p=0;p<k;p++)if(!(T>>p&1)&&w[T]+wbar[p]>=0.5-1e-9){ double v=e[T]; unsigned x=T&nb[p]; while(x){int u=__builtin_ctz(x);x&=x-1;v+=0.5*I.y[u]-a[u];} if(v<lim) out.push_back({v,T,p}); }
  }
  sort(out.begin(),out.end(),[](const Cand&a,const Cand&b){return a.v<b.v;});
}
static void jacobi(double A[20][20],double*ev,double U[20][20]){
  for(int i=0;i<k;i++)for(int j=0;j<k;j++)U[i][j]=i==j;
  for(int s=0;s<50;s++){double off=0;for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)off+=A[i][j]*A[i][j];if(off<1e-24)break;
   for(int p=0;p<k;p++)for(int q=p+1;q<k;q++)if(fabs(A[p][q])>1e-18){double th=(A[q][q]-A[p][p])/(2*A[p][q]);double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1));double c=1/sqrt(t*t+1),sn=t*c;
     for(int i=0;i<k;i++){double x=A[i][p],y=A[i][q];A[i][p]=c*x-sn*y;A[i][q]=sn*x+c*y;} for(int i=0;i<k;i++){double x=A[p][i],y=A[q][i];A[p][i]=c*x-sn*y;A[q][i]=sn*x+c*y;} for(int i=0;i<k;i++){double x=U[i][p],y=U[i][q];U[i][p]=c*x-sn*y;U[i][q]=sn*x+c*y;}}}
  for(int i=0;i<k;i++)ev[i]=A[i][i];
}
static void initbasis(Cell&C){ // t, uniform half, monomial slacks except one edge monomial (then t=1/8)
  Col t;t.type=0; Col u;u.type=2;u.a=-1;u.b=-1; int eu=-1,ev=-1; for(int i=0;i<k&&eu<0;i++)for(int j=i+1;j<k;j++)if(nb[i]>>j&1){eu=i;ev=j;break;}
  pertb[idx[eu][ev]]=0; C.bas.clear(); C.bas.push_back(t); C.bas.push_back(u);
  for(int i=0;i<k;i++)for(int j=i;j<k;j++)if(!(i==eu&&j==ev)){Col c;c.type=1;c.a=i;c.b=j;C.bas.push_back(c);} refactor(C);
}
// Try to get a basis that is feasible for the unperturbed right-hand side and has t<=1/50.
static long nresolve=0,nfresh=0;
static bool tighten(const Cell&C,Cell&K){
  K=C; if(repair(K)&&K.Bi[tpos(K)*R+N]<=B0+1e-12) return true;
  V save=pertb; double saveT=TARGET; TARGET=-1; bool ok=false; uniform_real_distribution<double>U(0.1,1);
  for(int tr=0;tr<8&&!ok;tr++){ nresolve++; double e=(tr%2)?1e-9:1e-8; for(int j=0;j<N;j++)pertb[j]=-e*U(rng); pertb[N]=1;
    K=C; initbasis(K); int s=simplex(K,20000); if(s!=0) continue; refactor(K); 
    bool good=K.Bi[tpos(K)*R+N]<=B0+1e-12; for(int i=0;i<R&&good;i++)if(K.bas[i].type!=0&&K.Bi[i*R+N]<-1e-11)good=false;
    if(!good&&K.Bi[tpos(K)*R+N]<=B0+1e-12) good=repair(K)&&K.Bi[tpos(K)*R+N]<=B0+1e-12;
    ok=good; }
  pertb=save; TARGET=saveT; return ok;
}
static FILE*out=nullptr;
static void dumpForm(const Form&f){for(int i=0;i<k;i++)fprintf(out,"%s%lld",i?",":"",f.z[i]);}
static void leaf(const Cell&C,const char*tag){
  if(!out)return; fprintf(out,"%s %s %d %d",tag,C.path.empty()?"-":C.path.c_str(),(int)C.G.size(),0); fprintf(out,"\n");
  // basis columns with float values, in original integer forms
  for(int i=0;i<R;i++){const Col&c=C.bas[i];double x=0; x=C.Bi[i*R+N]; // unperturbed solution (b=e_N)
    if(c.type==0)fprintf(out,"t %.12g\n",x);
    else if(c.type==1)fprintf(out,"c %d %d %.12g\n",c.a,c.b,x/(C.G[c.a].nrm*C.G[c.b].nrm));
    else if(c.type==2){fprintf(out,"s %d %d %.12g",c.a,c.b,x);
      if(c.a>=0){ // bases of the two small LPs that prove validity of (T,p) on the cell
        for(int sd=0;sd<2;sd++){ V f(k); unsigned U=sd?(c.a|1u<<c.b):c.a; for(int i=0;i<k;i++)f[i]=(sd?-1:1)*(2*(int)((U>>i)&1)-1); vector<int> bs; double v=SmallLP::solve(C.G,f,&bs);
          fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); } }
      fprintf(out,"\n"); }
    else {fprintf(out,"q ");for(int j=0;j<k;j++)fprintf(out,"%s%d",j?",":"",c.l[j]);fprintf(out," %.12g\n",x/1024.0);}
  } fprintf(out,"e\n");
}
int main(int argc,char**argv){
  // args: g6 maxcells timelimit outfile [prefix] [sqrounds]
  string g=argv[1]; long maxc=atol(argv[2]); double tl=atof(argv[3]); if(argc>4&&strcmp(argv[4],"-"))out=fopen(argv[4],"w");
  int sqr=argc>5?atoi(argv[5]):25; double margin=argc>6?atof(argv[6]):0.004; bool sym=argc>7?atoi(argv[7]):0; int verb=argc>8?atoi(argv[8]):0;
  k=g[0]-63; {int b=6,val=0;size_t p=1;for(int j=1;j<k;j++)for(int i=0;i<j;i++){if(b==6){val=g[p++]-63;b=0;}if(val>>(5-b)&1){nb[i]|=1u<<j;nb[j]|=1u<<i;}b++;}}
  N=0;for(int i=0;i<k;i++)for(int j=i;j<k;j++)idx[i][j]=idx[j][i]=N++; R=N+1;
  Cell r; for(int i=0;i<k;i++){vector<long long>z(k,0);z[i]=1;r.G.push_back(mk(z));}
  int nmis=0; for(unsigned S=1;S<(1u<<k);S++){bool ok=true;unsigned cov=S;for(int i=0;i<k&&ok;i++)if(S>>i&1){if(nb[i]&S)ok=false;cov|=nb[i];} if(ok&&cov==(1u<<k)-1){vector<long long>z(k);for(int i=0;i<k;i++)z[i]=2-5*(long long)((S>>i)&1);r.G.push_back(mk(z));nmis++;}}
  if(sym){ // chain of orbit representatives under pointwise stabilisers
    vector<vector<int>> aut; vector<int> perm(k,-1); 
    struct Rec{static void go(int i,vector<int>&p,unsigned used,vector<vector<int>>&A){ if(i==k){A.push_back(p);return;} for(int v=0;v<k;v++)if(!(used>>v&1)){bool ok=__builtin_popcount(nb[i])==__builtin_popcount(nb[v]);for(int j=0;j<i&&ok;j++)if(((nb[i]>>j)&1)!=((nb[v]>>p[j])&1))ok=false;if(ok){p[i]=v;go(i+1,p,used|1u<<v,A);}}}};
    Rec::go(0,perm,0,aut); fprintf(stderr,"|Aut|=%zu\n",aut.size());
    while(aut.size()>1){ int ba=-1;unsigned bo=0; for(int a=0;a<k;a++){unsigned o=0;for(auto&p:aut)o|=1u<<p[a]; if(__builtin_popcount(o)>__builtin_popcount(bo)){bo=o;ba=a;}}
      for(int b=0;b<k;b++)if((bo>>b&1)&&b!=ba){vector<long long>z(k,0);z[ba]=1;z[b]=-1;r.G.push_back(mk(z));}
      vector<vector<int>> A2;for(auto&p:aut)if(p[ba]==ba)A2.push_back(p);aut=A2; }
  }
  if(out){fprintf(out,"G %s %d sym=%d\n",g.c_str(),k,sym);for(auto&f:r.G){fprintf(out,"g ");dumpForm(f);fprintf(out,"\n");}}
  pertb.assign(R,0.0); pertb[N]=1; uniform_real_distribution<double>U(0.5,1); for(int j=0;j<N;j++)pertb[j]=-1e-8*U(rng);
  r.strats.push_back({-1,-1}); initbasis(r);
  r.depth=0; r.path="";
  size_t forms0=r.G.size();
  // argv[9]: "bfs:N:file" = expand breadth-first until N open cells, then dump them; "sub:path:h;h;.." = start at that cell
  long bfsN=0; string dumpf; vector<vector<long long>> hist;
  if(argc>9){ string a=argv[9]; 
    if(a.rfind("bfs:",0)==0){size_t q=a.find(':',4);bfsN=atol(a.substr(4,q-4).c_str());dumpf=a.substr(q+1);}
    else if(a.rfind("sub:",0)==0){ size_t q=a.find(':',4); string path=a.substr(4,q-4), hs=a.substr(q+1); size_t p=0;
      for(size_t d=0;d<path.size();d++){ size_t e=hs.find(';',p); string one=hs.substr(p,e==string::npos?string::npos:e-p); p=e==string::npos?hs.size():e+1;
        vector<long long>h; stringstream ss(one); string tok; while(getline(ss,tok,','))h.push_back(atoll(tok.c_str()));
        if((int)h.size()!=k){fprintf(stderr,"bad sub\n");return 2;}
        r.G.push_back(mk(path[d]=='0'?h:neg(h))); }
      r.path=path; r.depth=path.size(); initbasis(r); } }
  auto t0=chrono::steady_clock::now(); auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  vector<Cell> st; st.push_back(r); long cells=0,leaves=0,tight=0,empty=0,nval=0,nspa=0; int maxd=0; bool done=true;
  vector<Cand> cd; double wb[20];
  while(!st.empty()){
    if(bfsN&&(long)st.size()>=bfsN){ // dump the open cells (path and signed split history) and stop
      FILE*df=fopen(dumpf.c_str(),"w"); size_t n0=forms0; for(auto&c:st){ fprintf(df,"%s:",c.path.c_str()); for(size_t j=n0;j<c.G.size();j++){ if(j>n0)fprintf(df,";"); auto hh=c.G[j]; bool pos=c.path[j-n0]=='0'; for(int i=0;i<k;i++)fprintf(df,"%s%lld",i?",":"",(long long)(pos?hh.z[i]:-hh.z[i])); } fprintf(df,"\n"); }
      fclose(df); break; }
    Cell C; if(bfsN){C=move(st.front());st.erase(st.begin());} else {C=move(st.back()); st.pop_back();} cells++; maxd=max(maxd,C.depth);
    if(cells>maxc||el()>tl){done=false;break;}
    if(maxform(C,vector<long long>(k,0))==-INFINITY){ empty++; leaves++; if(out){fprintf(out,"E %s\n",C.path.empty()?"-":C.path.c_str());} continue; }
    map<int,double> cT; map<int,double> cU;
    auto over=[&](int T){auto it=cT.find(T);if(it!=cT.end())return it->second;return cT[T]=maxform(C,hT(T));};
    auto under=[&](int U_){auto it=cU.find(U_);if(it!=cU.end())return it->second;return cU[U_]=maxform(C,neg(hT(U_)));};
    refactor(C); int status=0; YInfo I; int firstT=-1,firstp=-1; vector<Cand> bad; int sqdone=0; double tcur=1;
    for(int round=0;round<200;round++){
      status=simplex(C,20000); int ti=tpos(C); tcur=C.x[ti];
      if(status==1||status==2) break;
      double t0x=C.Bi[ti*R+N]; if(verb>1&&t0x<B0+1e-7) printf("near-tight t0-1/50=%.3g tpert=%.3g round=%d status=%d\n",t0x-B0,tcur-B0,round,status);
      if(t0x<=B0+1e-12){ Cell K; if(tighten(C,K)){C=move(K);status=4;break;} nrep++; }
      getY(C,ti,I); rankS(I,tcur-1e-7,cd,wb); int add=0,chk=0; bad.clear();
      for(auto&c:cd){ if(++chk>3000)break; bool have=false;for(auto&q:C.strats)if(q.first==c.T&&q.second==c.p)have=true; if(have)continue;
        if(over(c.T)<=1e-9&&under(c.T|1<<c.p)<=1e-9){C.strats.push_back({c.T,c.p});if(++add>=8)break;}
        else if(bad.size()<600) bad.push_back(c); }
      if(add) continue;
      if(sqdone<sqr&&tcur<B0+margin){ double A[20][20],ev[20],U_[20][20]; memcpy(A,I.Y,sizeof A); jacobi(A,ev,U_); int na=0;
        for(int q=0;q<k;q++)if(ev[q]<-1e-6){double mx=0;for(int i=0;i<k;i++)mx=max(mx,fabs(U_[i][q]));vector<int>l(k);for(int i=0;i<k;i++)l[i]=(int)lround(U_[i][q]/mx*32);
          double s=0;for(int i=0;i<k;i++)for(int j=0;j<k;j++)s+=I.Y[i][j]*l[i]*l[j]; if(s<0){C.sq.push_back(l);na++;}}
        if(na){sqdone++;continue;} }
      break;
    }
    if(verb>1){printf("status %d t=%g ti=%d x0=%g tau=%g\n",status,tcur,tpos(C),C.x[0],I.tau);for(int i=0;i<k;i++){for(int j=0;j<k;j++)printf("%.3f ",I.Y[i][j]);printf("\n");}}
    if(status==3) fprintf(stderr,"simplex iteration limit\n");
    if(status==1||status==2){leaves++; // optimise a little further: more slack means shorter exact numbers
      double sv=TARGET; TARGET=SLACKT; if(status==1){Cell K=C; int s2=simplex(K,400); if(K.Bi[tpos(K)*R+N]<=C.Bi[tpos(C)*R+N]&&s2!=2)C=move(K);} TARGET=sv; leaf(C,"L");continue;}
    if(status==4){leaves++;tight++;leaf(C,"T");continue;}
    // branch
    vector<long long> h; 
    double bestsc=-1; int nb_=0;
    auto present=[&](const vector<long long>&z){ vector<long long> m=neg(z); for(auto&f:C.G)if(f.z==z||f.z==m)return true; return false; };
    if(SB==0) for(auto&c:bad){ if(nb_>=6)break; bool good=false; double a=over(c.T),b=under(c.T|1<<c.p);
      for(int side=0;side<2;side++){ double v=side?b:a; if(v<=1e-9)continue; vector<long long>z=side?hT(c.T|1<<c.p):neg(hT(c.T)); double lo=maxform(C,z); double dep=min(v,lo); if(dep<=1e-5||present(z)) continue; good=true;
        double sc=(tcur-c.v)*min(dep,0.08); if(sc>bestsc){bestsc=sc;h=z;} } nb_+=good; }
    else { // strong branching: simulate both children of the most promising hyperplanes for a few pivots
      struct HC{double sc;vector<long long>z;}; vector<HC> hc; set<int> seen; int lim=0;
      for(auto&c:bad){ if(lim>=SBPOOL)break; double a=over(c.T),b=under(c.T|1<<c.p);
        for(int side=0;side<2;side++){ double v=side?b:a; if(v<=1e-9)continue; int U=side?(c.T|1<<c.p):c.T; if(!seen.insert(U).second)continue; vector<long long>z=side?hT(U):neg(hT(U)); double lo=maxform(C,z); double dep=min(v,lo); if(dep<=1e-5||present(z))continue; lim++; hc.push_back({(tcur-c.v)*min(dep,0.08),z}); } }
      stable_sort(hc.begin(),hc.end(),[](const HC&x,const HC&y){return x.sc>y.sc;}); if((int)hc.size()>SB)hc.resize(SB);
      auto child=[&](const vector<long long>&z){ Cell K=C; K.G.push_back(mk(z)); int add=0,tst=0; for(auto&c:bad){ if(++tst>40||add>=8)break; if(maxform(K,hT(c.T))<=1e-9&&maxform(K,neg(hT(c.T|1<<c.p)))<=1e-9){K.strats.push_back({c.T,c.p});add++;} } int st=simplex(K,SBPIV); double t=K.x[tpos(K)]; if(st==1||st==2)t=TARGET; return min(t,tcur); };
      double gap=tcur-TARGET;
      int stale=0;
      for(auto&x:hc){ if(++stale>SBLOOK)break; double d0=(tcur-child(x.z))/gap; if(max(d0,1e-4)<=bestsc)continue; double d1=(tcur-child(neg(x.z)))/gap; double sc=max(d0,1e-4)*max(d1,1e-4); if(sc>bestsc){bestsc=sc;h=x.z;stale=0;} if(bestsc>0.9999)break; } }
    if(h.empty()&&!C.fresh){ C.fresh=true; initbasis(C); nfresh++; cells--; st.push_back(move(C)); continue; } // first retry from a clean basis: the inherited one may be numerically bad
    if(h.empty()){ // spatial split through the pseudo-mean
      double A[20][20],ev[20],U_[20][20]; for(int i=0;i<k;i++)for(int j=0;j<k;j++)A[i][j]=I.Y[i][j]-I.y[i]*I.y[j]; jacobi(A,ev,U_); vector<int> od(k); for(int i=0;i<k;i++)od[i]=i; sort(od.begin(),od.end(),[&](int a,int b){return ev[a]>ev[b];});
      for(int att=0;att<2*k&&h.empty();att++){ int q=od[att/2]; double sc=0; for(int i=0;i<k;i++)sc=max(sc,fabs(U_[i][q])); vector<long long> u(k); for(int i=0;i<k;i++)u[i]=llround(U_[i][q]/sc*64);
        double hi=maxform(C,u), lo=-maxform(C,neg(u)); if(hi-lo<0.05) continue; // width (u has entries up to 64) of the cell in direction u (total weight 1)
        double m=0,sy=0; for(int i=0;i<k;i++){m+=u[i]*I.y[i];sy+=I.y[i];} m/=sy; if(att%2||m<lo+0.15*(hi-lo)||m>hi-0.15*(hi-lo)) m=(lo+hi)/2; // always a genuine cut
        vector<long long> z(k); for(int i=0;i<k;i++)z[i]=llround(8*(u[i]-m)); if(present(z))continue; if(min(maxform(C,z),maxform(C,neg(z)))<=1e-6)continue; h=z; }
      if(h.empty()){ fprintf(stderr,"no cut found at %s\n",C.path.c_str()); done=false; break; } nspa++; }
    else nval++;
    if(verb){ printf("w="); for(int i=0;i<k;i++)printf("%.5f ",I.y[i]); printf(" h="); for(auto z:h)printf("%lld ",z); printf("\n"); }
    if(verb) printf("%ld d=%d open=%zu t=%.6f strats=%zu sq=%zu forms=%zu\n",cells,C.depth,st.size(),tcur,C.strats.size(),C.sq.size(),C.G.size());
    if(out){fprintf(out,"S %s ",C.path.empty()?"-":C.path.c_str());for(int i=0;i<k;i++)fprintf(out,"%s%lld",i?",":"",h[i]);fprintf(out,"\n");}
    // keep only squares in basis
    { vector<vector<int>> keep; for(auto&c:C.bas)if(c.type==3)keep.push_back(c.l); C.sq=keep; }
    C.fresh=false; Cell D=C; C.depth++;D.depth++; C.path+="0"; D.path+="1"; C.G.push_back(mk(h)); D.G.push_back(mk(neg(h)));
    st.push_back(move(C)); st.push_back(move(D));
  }
  if(out){fprintf(out,"END done=%d cells=%ld leaves=%ld\n",done,cells,leaves);fclose(out);}
  printf("%s k=%d forms0=%zu done=%d cells=%ld leaves=%ld tight=%ld empty=%ld splits(valid=%ld spatial=%ld) maxdepth=%d open=%zu pivots=%lld repairfail=%ld resolves=%ld restarts=%ld time=%.1fs\n",g.c_str(),k,r.G.size(),done,cells,leaves,tight,empty,nval,nspa,maxd,st.size(),pivots,nrep,nresolve,nfresh,el());
  return done?0:3;
}
