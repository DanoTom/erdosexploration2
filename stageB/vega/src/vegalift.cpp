// vegalift.cpp -- lifted version (mean degrees x_k0=e_k/w_p, x_k1=e_k/w_q as extra linear variables; no partial-cost codes, no ratio conditions).
// vegasearch.cpp -- fork of ../../src/cellsearch.cpp for the finite problem of ../README.md (Vega graphs of every index).
// Extra variables e_1..e_m of degree 2, quadratic constraints C_k(w,e)>=0 (column type 4), circular orders (type 5), slack e_k>=0 (type 6).
// Floating point; nothing here is trusted.
#include <unistd.h>
#include <sstream>
#include <fstream>
#include <iostream>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <map>
#include <unordered_map>
#include <set>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <memory>
using namespace std;
typedef vector<double> V;
static int kb; static inline int XV(int q,int s){return kb+2*q+s;}
static int k,N,R,NQ,ne; static unsigned nb[32]; static double Ad[32][32];
static int idx[32][32]; static int pp[8],pq[8]; static unsigned pn[32],na[32]; static int pid[32][32]; static vector<vector<double>> QC; static double LAM=0.2;
struct Ord{ vector<int> o; int O; vector<double> col; vector<long long> val; }; static vector<Ord> OP;
struct CCon{ vector<double> col; double nrm; vector<vector<long long>> f; int id[4]; }; static vector<CCon> CC; // valid when all forms f are >=0 on the cell
static int npart(int p,int w){ for(int q=0;q<ne;q++) if((w?pq[q]:pp[q])==p) return q; return -1; } /* w=0: p first of the pair, 1: p second */ static const double B0=0.02;
static double TT[8]; static long TN[8]; struct Tm{int i;chrono::steady_clock::time_point t;Tm(int i):i(i),t(chrono::steady_clock::now()){} ~Tm(){TT[i]+=chrono::duration<double>(chrono::steady_clock::now()-t).count();TN[i]++;}}; static mt19937_64 rng(128); static int envi(const char*n,int d){const char*e=getenv(n);return e?atoi(e):d;}
struct Form{ V c; vector<long long> z; double nrm; }; // integer form z, normalised doubles c=z/nrm
static Form mk(const vector<long long>&z){Form f;f.z=z;f.nrm=0;for(auto x:z)f.nrm+=double(x)*x;f.nrm=sqrt(f.nrm);if(f.nrm==0)f.nrm=1;f.c.resize(z.size());for(size_t i=0;i<z.size();i++)f.c[i]=z[i]/f.nrm;return f;}

// ---------- small LP: maximise c.w over {sum w=1, g_a(w)>=0} by simplex on   tau*1 - sum mu_a g_a = c  ----------
struct SmallLP{ // returns max; +inf never (w>=0 included); infeasible -> -inf
  static double solve(const vector<Form>&G,const V&c,vector<int>*basout=nullptr){ Tm tm(0);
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

static const int ZT[6]={0,4,2,6,3,5}; /* thresholds in eighths */
struct Col{ int type; int a,b; vector<int> l; }; // type 0: t ; 1: product g_a g_b ; 2: strategy (a=T,b=p) ; 3: square l
struct Cell{ vector<signed char> ov,cv; bool ccdone=false; bool fresh=false; vector<Form> G; vector<Col> bas; vector<double> Bi; V x; int depth; vector<pair<int,int>> strats; vector<vector<int>> sq; string path; };

static inline double lnorm(const vector<int>&l){ double n=0; for(int x:l)n+=(double)x*x; return n; }
static void colvec(const Cell&C,const Col&c,V&v){
  v.assign(R,0.0);
  if(c.type==0){ for(int i=0;i<kb;i++)for(int j=i;j<kb;j++) v[idx[i][j]]=(i==j)?1:2; }
  else if(c.type==1){ const V&p=C.G[c.a].c,&q=C.G[c.b].c; for(int i=0;i<k;i++){ v[idx[i][i]]=-p[i]*q[i]; for(int j=i+1;j<k;j++) v[idx[i][j]]=-(p[i]*q[j]+p[j]*q[i]); } }
  else if(c.type==2){
    int T=c.a,p=c.b; v[N]=1; auto E=[&](int q){return idx[pp[q]][XV(q,0)];};
    if(T<0){ for(int i=0;i<kb;i++)for(int j=i+1;j<kb;j++) if(nb[i]>>j&1) v[idx[i][j]]-=0.25; for(int q=0;q<ne;q++)v[E(q)]-=0.25; }
    else{
      for(int i=0;i<kb;i++)if(T>>i&1)for(int j=i+1;j<kb;j++)if((T>>j&1)&&(nb[i]>>j&1)) v[idx[i][j]]-=1;
      for(int u=0;u<kb;u++) if((T>>u&1)&&(nb[p]>>u&1)) for(int j=0;j<kb;j++) v[idx[u][j]]-= 0.5-((T>>j)&1);
      for(int q=0;q<ne;q++){ if((T>>pp[q]&1)&&(T>>pq[q]&1)) v[E(q)]-=1; for(int sd=0;sd<2;sd++) if((sd?pq[q]:pp[q])==p&&(T>>(sd?pp[q]:pq[q])&1)) for(int j=0;j<kb;j++) v[idx[XV(q,sd)][j]]-=0.5-((T>>j)&1); }
    }
  } else if(c.type==4){ for(int j=0;j<N;j++)v[j]=-QC[c.a][j]; }
  else if(c.type==5){ const auto&q=OP[c.a].col; for(int j=0;j<N;j++)v[j]=-q[j]; v[N]=1; }
  
  else { double n2=lnorm(c.l); for(int i=0;i<k;i++)for(int j=i;j<k;j++) v[idx[i][j]]=-(double)c.l[i]*c.l[j]*((i==j)?1:2)/n2; }
}
static unordered_map<long long,int> SCix; static vector<V> SCP;
static const double* scol(const Cell&C,int T,int pv){ long long key=((long long)T<<8)^(pv+1); auto it=SCix.find(key); if(it!=SCix.end())return SCP[it->second].data(); Col z;z.type=2;z.a=T;z.b=pv; V v; colvec(C,z,v); SCix[key]=SCP.size(); SCP.push_back(v); return SCP.back().data(); }
static V pertb;
static void refactor(Cell&C){ Tm tm(6); // recompute inverse by Gauss-Jordan with partial pivoting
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
struct YInfo{ double e[8]; double Y[32][32]; double y[32]; double tau; };
static void getYv(const double*y,YInfo&I){ for(int i=0;i<k;i++)for(int j=i;j<k;j++)I.Y[i][j]=I.Y[j][i]=y[idx[i][j]]; I.tau=y[N]; for(int q=0;q<ne;q++)I.e[q]=I.Y[pp[q]][XV(q,0)]; for(int i=0;i<k;i++){I.y[i]=0;for(int j=0;j<kb;j++)I.y[i]+=I.Y[i][j];} }

static void getY(const Cell&C,int ti,YInfo&I){ getYv(&C.Bi[ti*R],I); }
static int RL=envi("RL",1000); static int TOPK=envi("TOPK",4); static int RFR=envi("RFR",250); static double CCW=getenv("CCW")?atof(getenv("CCW")):1.0, CCG=getenv("CCG")?atof(getenv("CCG")):2e-4;
static int SB=envi("SB",20),SBPOOL=envi("SBPOOL",40),SBPIV=envi("SBPIV",100),SBLOOK=envi("SBLOOK",5);
static double TARGET=0.02-2e-6, SLACKT=getenv("SLACKT")?atof(getenv("SLACKT")):0.0198;
static int ordvalid(const Cell&C,int q){ V c(k,0.0); for(int i=0;i<kb;i++)c[i]=-(double)OP[q].val[i]; return SmallLP::solve(C.G,c)<=1e-9; }
// simplex over products/strategies/squares ; returns status 0 optimal, 1 reached target, 2 unbounded, 3 iteration limit
static int simplex(Cell&C,int maxit){ Tm tm(1);
  int since=0; bool st=false; int m=C.G.size(); vector<double> GY(m*k); YInfo I; int ti=tpos(C);
  for(int it=0;it<maxit;it++){
    if(C.x[ti]<TARGET) return 1;
    getY(C,ti,I);
    for(int a=0;a<m;a++)for(int j=0;j<k;j++){double s=0;for(int i=0;i<k;i++)s+=C.G[a].c[i]*I.Y[i][j];GY[a*k+j]=s;}
    bool near=fabs(C.x[ti]-0.02)<1e-6; double best=near?-1e-11:-1e-8; Col c; c.type=-1; static thread_local vector<pair<double,array<int,3>>> pool; pool.clear(); double tol0=best;
    for(int a=0;a<m;a++)for(int b=a;b<m;b++){double s=0;const double*g=&GY[a*k];const double*h=C.G[b].c.data();for(int j=0;j<k;j++)s+=g[j]*h[j]; if(s<tol0){pool.push_back({s,{1,a,b}}); if(s<best){best=s;c.type=1;c.a=a;c.b=b;}}}
    for(auto&sp:C.strats){ Col z;z.type=2;z.a=sp.first;z.b=sp.second; const double*v=scol(C,z.a,z.b); const double*y=&C.Bi[ti*R]; double s=0;for(int j=0;j<R;j++)s-=y[j]*v[j]; if(s*3<tol0){pool.push_back({s*3,{2,z.a,z.b}}); if(s*3<best){best=s*3;c=z;}} }
    for(size_t q=0;q<C.sq.size();q++){ double s=0; auto&l=C.sq[q]; for(int i=0;i<k;i++){double u=0;for(int j=0;j<k;j++)u+=I.Y[i][j]*l[j];s+=u*l[i];} s/=lnorm(l); if(s<tol0){pool.push_back({s,{3,(int)q,0}}); if(s<best){best=s;c.type=3;c.l=l;}} }
    {const double*y=&C.Bi[ti*R]; for(size_t q=0;q<QC.size();q++){double s=0;for(int j=0;j<N;j++)s+=y[j]*QC[q][j]; if(s<tol0){pool.push_back({s,{4,(int)q,0}}); if(s<best){best=s;c.type=4;c.a=q;}}}
     C.ov.resize(OP.size(),-1); for(size_t q=0;q<OP.size();q++){ if(C.ov[q]==0)continue; double s=-y[N];for(int j=0;j<N;j++)s+=y[j]*OP[q].col[j]; if(s*3<best){ if(C.ov[q]<0)C.ov[q]=ordvalid(C,q); if(C.ov[q]==1){best=s*3;c.type=5;c.a=q;pool.push_back({s*3,{5,(int)q,0}});} } } }
    if(c.type<0) return 0;
    if(TOPK>1&&pool.size()>1){ int K=min<int>(TOPK,pool.size()); partial_sort(pool.begin(),pool.begin()+K,pool.end()); static thread_local V v,d; double bi=-1; 
      static thread_local vector<int> nz; for(int t=0;t<K;t++){ Col z; z.type=pool[t].second[0]; z.a=pool[t].second[1]; z.b=pool[t].second[2]; if(z.type==3)z.l=C.sq[z.a]; colvec(C,z,v); d.assign(R,0.0); nz.clear(); for(int j=0;j<R;j++)if(v[j]!=0)nz.push_back(j);
        if((int)nz.size()*3<R){ for(int i=0;i<R;i++){double q=0;const double*b=&C.Bi[i*R];for(int j:nz)q+=b[j]*v[j];d[i]=q;} } else for(int i=0;i<R;i++){double q=0;const double*b=&C.Bi[i*R];for(int j=0;j<R;j++)q+=b[j]*v[j];d[i]=q;}
        double th=1e300; for(int i=0;i<R;i++)if(i!=ti&&d[i]>1e-9)th=min(th,max(0.0,C.x[i])/d[i]); if(th>1e299){c=z;break;} double im=th*d[ti]; if(im>bi){bi=im;c=z;} } }
    if(!pivot(C,c,ti,st)) return 2;
    if(++since>=RFR){refactor(C);since=0;}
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
    getY(C,ti,I); double Z[32][32]; const double*z=&C.Bi[r*R]; for(int i=0;i<k;i++)for(int j=i;j<k;j++)Z[i][j]=Z[j][i]=z[idx[i][j]];
    for(int a=0;a<m;a++)for(int j=0;j<k;j++){double s=0,q=0;for(int i=0;i<k;i++){s+=C.G[a].c[i]*I.Y[i][j];q+=C.G[a].c[i]*Z[i][j];}GY[a*k+j]=s;GZ[a*k+j]=q;}
    double best=1e300,bal=0; Col c; c.type=-1; auto tr=[&](double rc,double al,Col&q){ if(al>-1e-9)return; double t=max(rc,0.0)/-al; if(t<best-1e-12||(t<best+1e-12&&-al>bal)){best=min(best,t);bal=-al;c=q;} };
    for(int a=0;a<m;a++)for(int b=a;b<m;b++){double s=0,q=0;const double*h=C.G[b].c.data();for(int j=0;j<k;j++){s+=GY[a*k+j]*h[j];q+=GZ[a*k+j]*h[j];} Col u;u.type=1;u.a=a;u.b=b; tr(s,-q,u);}
    for(auto&sp:C.strats){Col u;u.type=2;u.a=sp.first;u.b=sp.second;const double*vv=scol(C,u.a,u.b);double s=0,q=0;for(int j=0;j<R;j++){s-=C.Bi[ti*R+j]*vv[j];q+=z[j]*vv[j];}tr(s,q,u);}
    for(auto&l:C.sq){Col u;u.type=3;u.l=l;colvec(C,u,v);double s=0,q=0;for(int j=0;j<R;j++){s-=C.Bi[ti*R+j]*v[j];q+=z[j]*v[j];}tr(s,q,u);}
    {const double*y=&C.Bi[ti*R]; auto lin=[&](const double*q,int ty,int a,double nr){double s=-nr*y[N],t=-nr*z[N];for(int j=0;j<N;j++){s+=y[j]*q[j];t+=z[j]*q[j];} Col u;u.type=ty;u.a=a;tr(s,-t,u);};
     for(size_t q=0;q<QC.size();q++)lin(QC[q].data(),4,q,0); for(size_t q=0;q<OP.size()&&q<C.ov.size();q++)if(C.ov[q]==1)lin(OP[q].col.data(),5,q,1); }
    if(c.type<0) return false;
    V d(R); colvec(C,c,v); for(int i=0;i<R;i++){double s=0;for(int j=0;j<R;j++)s+=C.Bi[i*R+j]*v[j];d[i]=s;}
    double pv=d[r]; if(fabs(pv)<1e-10) return false; double*br=&C.Bi[r*R]; for(int j=0;j<R;j++)br[j]/=pv;
    for(int i=0;i<R;i++)if(i!=r&&d[i]!=0){double f=d[i];double*bi=&C.Bi[i*R];for(int j=0;j<R;j++)bi[j]-=f*br[j];}
    C.bas[r]=c; pivots++;
  }
  return false;
}
static double maxform(const Cell&C,const vector<long long>&z){ V c(k); for(int i=0;i<k;i++)c[i]=z[i]; return SmallLP::solve(C.G,c); }
static vector<long long> hT(unsigned T){vector<long long>z(k,0);for(int i=0;i<kb;i++)z[i]=2*(long long)((T>>i)&1)-1;return z;} // 2w(T)-s
static vector<long long> neg(vector<long long>z){for(auto&x:z)x=-x;return z;}


static int APEX=envi("APEX",30); static long napex=0;
struct Cand{double v;int T,p;};

static int PX[32][2],PU[32][2];
static void rankS(const YInfo&I,double lim,vector<Cand>&out,double*wbar){ Tm tm(3);
  int F=1<<kb; static vector<double> e,w,M; e.resize(F);w.resize(F);M.resize((size_t)F*k);
  double s=0; for(int i=0;i<kb;i++){wbar[i]=max(0.0,I.y[i]);s+=wbar[i];} for(int i=0;i<kb;i++)wbar[i]/=s;
  e[0]=0;w[0]=0;for(int j=0;j<k;j++)M[j]=0; out.clear();
  for(int T=0;T<F;T++){
    if(T){int v=__builtin_ctz(T);int S=T&(T-1); w[T]=w[S]+wbar[v]; double q=0; unsigned x=S&nb[v]; while(x){int u=__builtin_ctz(x);x&=x-1;q+=I.Y[u][v];} x=S&pn[v]; while(x){int u=__builtin_ctz(x);x&=x-1;q+=I.e[pid[u][v]];} e[T]=e[S]+q; double*a=&M[(size_t)T*k];double*b=&M[(size_t)S*k];for(int j=0;j<k;j++)a[j]=b[j]+I.Y[v][j];}
    if(w[T]>0.5+1e-9) continue;
    if(e[T]>lim+0.02) continue;
    double*a=&M[(size_t)T*k];
    for(int p=0;p<kb;p++)if(!(T>>p&1)&&w[T]+wbar[p]>=0.5-1e-9){ double v=e[T]; unsigned x=T&nb[p]; while(x){int u=__builtin_ctz(x);x&=x-1;v+=0.5*I.y[u]-a[u];}
      for(int g=0;g<2;g++){int X=PX[p][g]; if(X>=0&&(T>>PU[p][g]&1))v+=0.5*I.y[X]-a[X];}
      if(v<lim) out.push_back({v,T,p}); }
  }
  sort(out.begin(),out.end(),[](const Cand&a,const Cand&b){return a.v<b.v;});
}
// ---- circular orders: value of S^2/50+LAM*q(o) on the pseudo-moments
static inline int fA(int i,int j){ return pid[i][j]>=0? (pp[pid[i][j]]==i?2+pid[i][j]:1) : (nb[i]>>j&1); }
static int freeset(const vector<int>&o,const double*w){ unsigned in=0,ng=0; for(int x:o){in|=1u<<x;ng|=na[x];} double b=0;int bs=0; vector<int> f; for(int z=0;z<kb;z++)if(!(in>>z&1)&&!(ng>>z&1))f.push_back(z);
  int n=f.size(); if(n>10)n=10; for(int S=1;S<(1<<n);S++){double t=0;unsigned m=0,g=0;for(int i=0;i<n;i++)if(S>>i&1){t+=w[f[i]];m|=1u<<f[i];g|=na[f[i]];} if(!(m&g)&&t>b+1e-12){b=t;bs=m;}} return bs; }
static void ordcol(const vector<int>&o,int O,vector<double>&c){ c.assign(N,0.0); for(int i=0;i<kb;i++)for(int j=i;j<kb;j++)c[idx[i][j]]=(i==j?1:2)*B0; int m=o.size();
  for(int i:o){ for(int j=0;j<kb;j++)c[idx[i][j]]+=LAM*.3; for(int j=0;j<kb;j++)if(O>>j&1)c[idx[i][j]]-=LAM; }
  for(int i=0;i<m;i++){ int p=o[i]; c[idx[p][p]]-=LAM*.5; for(int d=1;d<m;d++){ int j=o[(i+d)%m]; bool st=false;int part=-1; for(int e=0;e<d;e++){int a=fA(o[(i+e)%m],j); if(a==1||(a>=2&&e)){st=true;break;} if(a>=2)part=a-2;} if(st)break; c[idx[p][j]]-=LAM; if(part>=0){c[idx[pp[part]][XV(part,0)]]+=LAM;break;} } } }
static double ordval(const vector<int>&o,int O,const YInfo&I){ int m=o.size(); double s=0; for(int i:o){ s+=.3*I.y[i]; for(int j=0;j<kb;j++)if(O>>j&1)s-=I.Y[i][j]; }
  for(int i=0;i<m;i++){ int p=o[i]; s-=.5*I.Y[p][p]; for(int d=1;d<m;d++){ int j=o[(i+d)%m]; bool st=false;int part=-1; for(int e=0;e<d;e++){int a=fA(o[(i+e)%m],j); if(a==1||(a>=2&&e)){st=true;break;} if(a>=2)part=a-2;} if(st)break; s-=I.Y[p][j]; if(part>=0){s+=I.e[part];break;} } } return s; }
static int ONS=envi("ONS",12),OFAIL=envi("OFAIL",250); static set<pair<vector<int>,int>> Oseen; static int nfixed=8;
static int findorders(const YInfo&I,double lim){ Tm tm(2); // returns number of new pool orders with value < lim
  double w[32]; double st=0; for(int i=0;i<kb;i++){w[i]=max(0.0,I.y[i]);st+=w[i];} int add=0; vector<pair<double,int>> pr; double Yt=0; for(int i=0;i<kb;i++)Yt+=I.y[i];
  for(size_t q=0;q<OP.size();q++)pr.push_back({ordval(OP[q].o,OP[q].O,I),(int)q}); sort(pr.begin(),pr.end());
  for(int it=0;it<ONS;it++){ vector<int> v; if(it<ONS/3&&it<(int)pr.size()) v=OP[pr[it].second].o; else { vector<int> b; for(int i=nfixed;i<kb;i++)b.push_back(i); // natural order X_0..X_l of each class, classes R,T,U
        for(int i:b)if(w[i]>1e-9)v.push_back(i); for(int i=0;i<nfixed;i++)if(w[i]>1e-9&&rng()%3)v.insert(v.begin()+rng()%(v.size()+1),i); }
    if(v.empty())continue; int O=freeset(v,w); double cur=ordval(v,O,I); int fail=0;
    while(fail<OFAIL){ auto u=v; int t=rng()%10; if(t<7&&u.size()>1){int i=rng()%u.size();int x=u[i];u.erase(u.begin()+i);u.insert(u.begin()+rng()%(u.size()+1),x);} else if(t<8&&u.size()>1)swap(u[rng()%u.size()],u[rng()%u.size()]); else {int z=rng()%kb; auto f=find(u.begin(),u.end(),z); if(f==u.end())u.insert(u.begin()+rng()%(u.size()+1),z); else if(u.size()>1)u.erase(f);}
      int O2=freeset(u,w); double q=ordval(u,O2,I); if(q<cur-1e-13){cur=q;v=u;O=O2;fail=0;} else {if(q<cur+1e-13){v=u;O=O2;} fail++;} }
    if(B0*Yt+LAM*cur<lim){ auto mi=min_element(v.begin(),v.end()); rotate(v.begin(),mi,v.end()); if(Oseen.insert({v,O}).second){ Ord q; q.o=v;q.O=O;ordcol(v,O,q.col); q.val.assign(kb,-1); for(int i:v)q.val[i]=1; for(int i=0;i<kb;i++)if(O>>i&1)q.val[i]=1; OP.push_back(q); add++; } } }
  return add; }
static void jacobi(double A[32][32],double*ev,double U[32][32]){
  for(int i=0;i<k;i++)for(int j=0;j<k;j++)U[i][j]=i==j;
  for(int s=0;s<50;s++){double off=0;for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)off+=A[i][j]*A[i][j];if(off<1e-24)break;
   for(int p=0;p<k;p++)for(int q=p+1;q<k;q++)if(fabs(A[p][q])>1e-18){double th=(A[q][q]-A[p][p])/(2*A[p][q]);double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1));double c=1/sqrt(t*t+1),sn=t*c;
     for(int i=0;i<k;i++){double x=A[i][p],y=A[i][q];A[i][p]=c*x-sn*y;A[i][q]=sn*x+c*y;} for(int i=0;i<k;i++){double x=A[p][i],y=A[q][i];A[p][i]=c*x-sn*y;A[q][i]=sn*x+c*y;} for(int i=0;i<k;i++){double x=U[i][p],y=U[i][q];U[i][p]=c*x-sn*y;U[i][q]=sn*x+c*y;}}}
  for(int i=0;i<k;i++)ev[i]=A[i][i];
}
static int verb=0; static string HTMP,MODEL; static long nhi=0;
// Tight points (value exactly 1/50) seen so far, normalised to total mass 1. A square can only help near them if its form vanishes on them.
static vector<V> TP;
static long nproj=0;
static void noteTight(const YInfo&I){ double A[32][32],ev[32],U[32][32]; memcpy(A,I.Y,sizeof A); jacobi(A,ev,U); int a=0; for(int i=0;i<k;i++)if(ev[i]>ev[a])a=i; double sec=0; for(int i=0;i<k;i++)if(i!=a)sec=max(sec,ev[i]); if(sec>1e-2*ev[a])return;
  V v(k); double s=0; for(int i=0;i<k;i++){v[i]=U[i][a]; if(i<kb)s+=v[i];} if(fabs(s)<1e-9)return; for(auto&x:v)x/=s; for(auto&t:TP){double d=0;for(int i=0;i<k;i++)d=max(d,fabs(t[i]-v[i]));if(d<1e-5)return;} TP.push_back(v); }
// integer forms close to the negative directions of Y and orthogonal to the rationalised span of the tight points of the cell
static int projsquares(Cell&C,const YInfo&I){ double A[32][32],ev[32],U[32][32]; memcpy(A,I.Y,sizeof A); jacobi(A,ev,U); vector<V> S; double top=0; for(int i=0;i<k;i++)top=max(top,ev[i]);
  for(int i=0;i<k;i++)if(ev[i]>1e-2*top){V v(k);double m=0;for(int j=0;j<k;j++)m=max(m,fabs(U[j][i]));for(int j=0;j<k;j++)v[j]=U[j][i]/m;S.push_back(v);}
  for(auto&t:TP){bool in=true;for(auto&g:C.G){double x=0,n=0;for(int j=0;j<k;j++){x+=g.c[j]*t[j];n=max(n,fabs(g.c[j]));}if(x<-1e-4*n){in=false;break;}} if(in){V v=t;double m=0;for(double x:v)m=max(m,fabs(x));for(double&x:v)x/=m;S.push_back(v);}}
  vector<int> piv; vector<V> B; // Gauss-Jordan with complete pivoting
  while((int)B.size()<k-1){ int r=-1,c=-1;double m=2e-3;for(size_t i=0;i<S.size();i++)for(int j=0;j<k;j++)if(fabs(S[i][j])>m){m=fabs(S[i][j]);r=i;c=j;} if(r<0)break; V v=S[r];double p=v[c];for(double&x:v)x/=p; S.erase(S.begin()+r);
    for(auto&w:S){double f=w[c];for(int j=0;j<k;j++)w[j]-=f*v[j];} for(auto&w:B){double f=w[c];for(int j=0;j<k;j++)w[j]-=f*v[j];} B.push_back(v);piv.push_back(c); }
  int d=B.size(); long long D=1; bool rat=true; vector<vector<pair<int,int>>> Q(d,vector<pair<int,int>>(k));
  for(int i=0;i<d&&rat;i++)for(int j=0;j<k&&rat;j++){ bool ok=false; for(int q=1;q<=12;q++){double x=B[i][j]*q,y=round(x);if(fabs(x-y)<q*1.5e-3){Q[i][j]={(int)y,q};ok=true;break;}} if(!ok)rat=false; else {D=D/__gcd(D,(long long)Q[i][j].second)*Q[i][j].second; if(D>400)rat=false;} }
  if(!rat){ D=1<<14; for(int i=0;i<d;i++)for(int j=0;j<k;j++)Q[i][j]={(int)lround(B[i][j]*D),(int)D}; }
  vector<char> isp(k,0); for(int c:piv)isp[c]=1; int na=0;
  for(int e=0;e<k;e++)if(ev[e]<-1e-10){ double mx=0;for(int j=0;j<k;j++)if(!isp[j])mx=max(mx,fabs(U[j][e])); if(mx<1e-6)continue; vector<long long> l(k,0); for(int j=0;j<k;j++)if(!isp[j])l[j]=D*llround(U[j][e]/mx*32);
    for(int i=0;i<d;i++){long long x=0;for(int j=0;j<k;j++)if(!isp[j])x-=l[j]/D*(long long)Q[i][j].first*(D/Q[i][j].second);l[piv[i]]=x;}
    long long g=0;for(auto x:l)g=__gcd(g,llabs(x)); if(!g)continue; double s=0,n=0;for(auto&x:l){x/=g;n+=(double)x*x;} for(int i=0;i<k;i++)for(int j=0;j<k;j++)s+=I.Y[i][j]*l[i]*l[j]; if(s/n>-1e-11)continue;
    vector<int> z(l.begin(),l.end()); if(find(C.sq.begin(),C.sq.end(),z)==C.sq.end()){C.sq.push_back(z);na++;} }
  if(verb>2){for(int i=0;i<d;i++){printf("  B%d",piv[i]);for(int j=0;j<k;j++)printf(" %.4f",B[i][j]);printf("\n");}}
  nproj+=na; if(verb>1)printf("  proj: tight pts %zu span %d %s D=%lld added %d\n",TP.size(),d,rat?"rational":"rounded",D,na); return na; }
static void initbasis(Cell&C){ // t, uniform half, monomial slacks except one edge monomial (then t=1/8)
  Col t;t.type=0; Col u;u.type=2;u.a=-1;u.b=-1; int eu=-1,ev=-1; for(int i=0;i<kb&&eu<0;i++)for(int j=i+1;j<kb;j++)if(nb[i]>>j&1){eu=i;ev=j;break;}
  pertb[idx[eu][ev]]=0; C.bas.clear(); C.bas.push_back(t); C.bas.push_back(u);
  for(int i=0;i<k;i++)for(int j=i;j<k;j++)if(!(i==eu&&j==ev)){Col c;c.type=1;c.a=i;c.b=j;C.bas.push_back(c);} refactor(C);
}
// Try to get a basis that is feasible for the unperturbed right-hand side and has t<=1/50.
static long nresolve=0,nfresh=0;
static bool tighten(const Cell&C,Cell&K){ Tm tm(4);
  K=C; if(repair(K)&&K.Bi[tpos(K)*R+N]<=B0+1e-12) return true;
  V save=pertb; double saveT=TARGET; TARGET=-1; bool ok=false; uniform_real_distribution<double>U(0.1,1);
  for(int tr=0;tr<8&&!ok;tr++){ nresolve++; double e=(tr%2)?1e-9:1e-8; for(int j=0;j<N;j++)pertb[j]=-e*U(rng); pertb[N]=1;
    K=C; initbasis(K); int s=simplex(K,20000); if(s!=0) continue; refactor(K); 
    bool good=K.Bi[tpos(K)*R+N]<=B0+1e-12; for(int i=0;i<R&&good;i++)if(K.bas[i].type!=0&&K.Bi[i*R+N]<-1e-11)good=false;
    if(!good&&K.Bi[tpos(K)*R+N]<=B0+1e-12) good=repair(K)&&K.Bi[tpos(K)*R+N]<=B0+1e-12;
    ok=good; }
  pertb=save; TARGET=saveT; return ok;
}

// unperturbed LP over all columns of the cell, solved by HiGHS; returns its optimum and the dual vector
static bool hisolve(Cell&C,double&t,V&y){ Tm tm(6); nhi++; vector<V> cs; V v; Col u; u.a=u.b=-1; u.type=0; colvec(C,u,v); cs.push_back(v); int m=C.G.size();
  for(auto&sp:C.strats){u.type=2;u.a=sp.first;u.b=sp.second;colvec(C,u,v);cs.push_back(v);} for(size_t q=0;q<OP.size()&&q<C.ov.size();q++)if(C.ov[q]==1){u.type=5;u.a=q;colvec(C,u,v);cs.push_back(v);}
  long long hd[3]={R,0,(long long)cs.size()-1}; for(auto&l:C.sq){u.type=3;u.l=l;colvec(C,u,v);cs.push_back(v);} for(size_t q=0;q<QC.size();q++){u.type=4;u.a=q;colvec(C,u,v);cs.push_back(v);}
  for(int a=0;a<m;a++)for(int b=a;b<m;b++){u.type=1;u.a=a;u.b=b;colvec(C,u,v);cs.push_back(v);}
  hd[1]=cs.size(); vector<long long> bi; { map<pair<int,int>,int> is; int c0=1; for(auto&sp:C.strats)is[sp]=c0++; map<int,int> io; for(size_t q=0;q<OP.size()&&q<C.ov.size();q++)if(C.ov[q]==1)io[q]=c0++; map<vector<int>,int> iq; for(auto&l:C.sq)iq[l]=c0++; int ch=c0, cp=c0+QC.size();
    for(auto&c:C.bas){ if(c.type==0)bi.push_back(0); else if(c.type==2)bi.push_back(is.count({c.a,c.b})?is[{c.a,c.b}]:-1); else if(c.type==5)bi.push_back(io.count(c.a)?io[c.a]:-1); else if(c.type==3)bi.push_back(iq.count(c.l)?iq[c.l]:-1); else if(c.type==4)bi.push_back(ch+c.a); else {long long a=min(c.a,c.b),b=max(c.a,c.b); bi.push_back(cp+a*m-a*(a-1)/2+(b-a));} }
    vector<long long> g; for(auto x:bi)if(x>=0)g.push_back(x); bi=g; } hd[2]=bi.size();
  FILE*p=popen(("python3 hi3.py "+MODEL+" "+HTMP+" 25"+(verb>1?" "+HTMP+"log":string(" /dev/null"))).c_str(),"w"); if(!p)return false; fwrite(hd,8,3,p); fwrite(bi.data(),8,bi.size(),p); for(auto&c:cs)fwrite(c.data(),8,R,p); if(pclose(p)!=0)return false;
  FILE*f=fopen(HTMP.c_str(),"rb"); if(!f)return false; V r(R+3); size_t g=fread(r.data(),8,R+3,f); if(g!=(size_t)R+3||r[0]!=1){fclose(f);return false;} t=r[1]; y.assign(r.begin()+2,r.begin()+2+R); int ns=(int)r[R+2]; V z(k);
  for(int q=0;q<ns;q++){ if(fread(z.data(),8,k,f)!=(size_t)k)break; vector<int> l(k); bool ok=true; for(int i=0;i<k;i++){if(fabs(z[i])>2e9)ok=false; else l[i]=(int)z[i];} if(ok&&find(C.sq.begin(),C.sq.end(),l)==C.sq.end())C.sq.push_back(l); } fclose(f);
  if(verb>1){ifstream lg(HTMP+"log");string l,la;while(getline(lg,l))la=l;printf("%s\n",la.c_str());} return true; }
static FILE*out=nullptr; static vector<double> QCn;
static void dumpForm(const Form&f){for(int i=0;i<k;i++)fprintf(out,"%s%lld",i?",":"",f.z[i]);}
static void leaf(const Cell&C,const char*tag,bool pool=false){ vector<Col> cols; if(pool){ Col u; u.a=u.b=-1; for(auto&sp:C.strats){u.type=2;u.a=sp.first;u.b=sp.second;cols.push_back(u);} for(size_t q=0;q<OP.size()&&q<C.ov.size();q++)if(C.ov[q]==1){u.type=5;u.a=q;u.b=0;cols.push_back(u);} for(auto&l:C.sq){u.type=3;u.l=l;cols.push_back(u);} } else cols=C.bas;
  if(!out)return; fprintf(out,"%s %s %d %d",tag,C.path.empty()?"-":C.path.c_str(),(int)C.G.size(),0); fprintf(out,"\n");
  // basis columns with float values, in original integer forms
  for(size_t i=0;i<cols.size();i++){const Col&c=cols[i];double x=pool?0:C.Bi[i*R+N]; // unperturbed solution (b=e_N)
    if(c.type==0)fprintf(out,"t %.12g\n",x);
    else if(c.type==1)fprintf(out,"c %d %d %.12g\n",c.a,c.b,x/(C.G[c.a].nrm*C.G[c.b].nrm));
    else if(c.type==4)fprintf(out,"h %d %.12g\n",c.a,x*QCn[c.a]);
    else if(c.type==5){ const Ord&q=OP[c.a]; fprintf(out,"o %d ",q.O); for(size_t i=0;i<q.o.size();i++)fprintf(out,"%s%d",i?",":"",q.o[i]); fprintf(out," %.12g",x); V f(k,0.0); for(int i=0;i<kb;i++)f[i]=-(double)q.val[i]; vector<int> bs; double v=SmallLP::solve(C.G,f,&bs); fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); fprintf(out,"\n"); }
    else if(c.type==2){fprintf(out,"s %d %d %.12g",c.a,c.b,x);
      if(c.a>=0){ // bases of the two small LPs that prove validity of (T,p) on the cell
        for(int sd=0;sd<2;sd++){ V f(k,0.0); unsigned U=sd?(c.a|1u<<c.b):c.a; for(int i=0;i<kb;i++)f[i]=(sd?-1:1)*(2*(int)((U>>i)&1)-1); vector<int> bs; double v=SmallLP::solve(C.G,f,&bs);
          fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); } }
      fprintf(out,"\n"); }
    else {fprintf(out,"q ");for(int j=0;j<k;j++)fprintf(out,"%s%d",j?",":"",c.l[j]);fprintf(out," %.12g\n",x/lnorm(c.l));}
  } fprintf(out,"e\n");
}
int main(int argc,char**argv){
  // args: g6 maxcells timelimit outfile [prefix] [sqrounds]
  string g=argv[1]; long maxc=atol(argv[2]); double tl=atof(argv[3]); if(argc>4&&strcmp(argv[4],"-"))out=fopen(argv[4],"w");
  int sqr=argc>5?atoi(argv[5]):25; double margin=argc>6?atof(argv[6]):0.004; bool sym=argc>7?atoi(argv[7]):0; verb=argc>8?atoi(argv[8]):0;
  ifstream mf(g); int nf,nq; mf>>k>>kb>>ne>>nf>>nq; memset(pid,-1,sizeof pid); for(int i=0;i<kb;i++)for(int j=0;j<kb;j++){int x;mf>>x;if(x)nb[i]|=1u<<j;} for(int i=0;i<kb;i++)na[i]=nb[i];
  for(int q=0;q<ne;q++){mf>>pp[q]>>pq[q]; pid[pp[q]][pq[q]]=pid[pq[q]][pp[q]]=q; pn[pp[q]]|=1u<<pq[q]; pn[pq[q]]|=1u<<pp[q]; na[pp[q]]|=1u<<pq[q]; na[pq[q]]|=1u<<pp[q];}
  for(int p=0;p<kb;p++){PX[p][0]=PX[p][1]=-1; for(int q=0;q<ne;q++){if(pp[q]==p){PX[p][0]=XV(q,0);PU[p][0]=pq[q];} if(pq[q]==p){PX[p][1]=XV(q,1);PU[p][1]=pp[q];}}}
  MODEL=argv[1]; HTMP=string(argc>4&&strcmp(argv[4],"-")?argv[4]:"hi")+".hi"+to_string((long)getpid());
  NQ=0;for(int i=0;i<k;i++)for(int j=i;j<k;j++)idx[i][j]=idx[j][i]=NQ++; N=NQ; R=N+1; if(getenv("LAM"))LAM=atof(getenv("LAM"));
  Cell r; for(int q=0;q<nf;q++){vector<long long>z(k);for(auto&x:z)mf>>x;r.G.push_back(mk(z));}
  for(int q=0;q<nq;q++){vector<double> c(N);double m=0;for(auto&x:c){mf>>x;m=max(m,fabs(x));}for(auto&x:c)x/=m;QC.push_back(c);QCn.push_back(1/m);} if(!mf){fprintf(stderr,"bad model\n");return 2;}
  if(out){fprintf(out,"G %s %d sym=%d lifted\n",g.c_str(),k,sym);for(auto&f:r.G){fprintf(out,"g ");dumpForm(f);fprintf(out,"\n");}}
  pertb.assign(R,0.0); pertb[N]=1; uniform_real_distribution<double>U(0.5,1); for(int j=0;j<N;j++)pertb[j]=-1e-8*U(rng);
  if(getenv("SEED"))rng.seed(atoi(getenv("SEED")));
  r.strats.push_back({-1,-1}); initbasis(r);
  r.depth=0; r.path="";
  size_t forms0=r.G.size(); FILE*hardf=getenv("HARD")?fopen(getenv("HARD"),"w"):nullptr; long nhard=0;
  // argv[9]: "bfs:N:file" = expand breadth-first until N open cells, then dump them; "sub:path:h;h;.." = start at that cell
  long bfsN=0; string dumpf; vector<vector<long long>> hist;
  if(argc>9){ string a=argv[9]; 
    if(a.rfind("bfs:",0)==0){size_t q=a.find(':',4);bfsN=atol(a.substr(4,q-4).c_str());dumpf=a.substr(q+1);}
    else if(a.rfind("sub:",0)==0){ size_t q=a.find(':',4); string path=a.substr(4,q-4), hs=a.substr(q+1); size_t p=0;
      for(size_t d=0;d<path.size();d++){ size_t e=hs.find(';',p); string one=hs.substr(p,e==string::npos?string::npos:e-p); p=e==string::npos?hs.size():e+1;
        vector<long long>h; stringstream ss(one); string tok; while(getline(ss,tok,','))h.push_back(atoll(tok.c_str())); if((int)h.size()==kb)h.resize(k,0);
        if((int)h.size()!=k){fprintf(stderr,"bad sub\n");return 2;}
        r.G.push_back(mk(path[d]=='0'?h:neg(h))); }
      r.path=path; r.depth=path.size(); initbasis(r); if(getenv("BFSN")){bfsN=atol(getenv("BFSN"));dumpf=getenv("BFSF");} } }
  auto t0=chrono::steady_clock::now(); auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  vector<Cell> st; st.push_back(r); long cells=0,leaves=0,tight=0,empty=0,nval=0,nspa=0; int maxd=0; bool done=true;
  vector<Cand> cd; double wb[32];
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
    refactor(C); int status=0; YInfo I; int firstT=-1,firstp=-1; vector<Cand> bad; int sqdone=0,nh=0,nhs=0; bool force=false; double tcur=1;
    for(int round=0;round<400;round++){
      status=simplex(C,RL); int ti=tpos(C); tcur=C.x[ti];
      if(status==1||status==2) break;
      double t0x=C.Bi[ti*R+N]; if(verb>1&&t0x<B0+1e-7) printf("near-tight t0-1/50=%.3g tpert=%.3g round=%d status=%d\n",t0x-B0,tcur-B0,round,status);
      bool hiY=false; V yh; static double EXT=getenv("EXT")?atof(getenv("EXT")):1e-12;
      if(t0x<=B0+1e-11||force){ force=false; Cell K=C; if(t0x<=B0+1e-11&&repair(K)&&K.Bi[tpos(K)*R+N]<=B0+1e-12){C=move(K);status=4;break;} nrep++; double th=1;
        if(hisolve(C,th,yh)){ if(verb>1)printf("  highs t-1/50=%.3g\n",th-B0); if(th<=B0+EXT){status=5;break;} hiY=true; if(++nhs>=4){ getYv(yh.data(),I); status=0; break; } } }   // no exact solution after 4 attempts: split
      if(hiY)getYv(yh.data(),I); else getY(C,ti,I); double teps=fabs(tcur-B0)<1e-6?1e-10:1e-7; rankS(I,tcur-teps,cd,wb); int add=0,chk=0; bad.clear();
      for(auto&c:cd){ if(++chk>3000)break; bool have=false;for(auto&q:C.strats)if(q.first==c.T&&q.second==c.p)have=true; if(have)continue;
        if(over(c.T)<=1e-9&&under(c.T|1<<c.p)<=1e-9){C.strats.push_back({c.T,c.p});if(++add>=8)break;}
        else if(bad.size()<600) bad.push_back(c); }
      size_t o0=OP.size(); if(ONS&&findorders(I,tcur-teps)){ C.ov.resize(OP.size(),-1); for(size_t q=o0;q<OP.size();q++){ C.ov[q]=ordvalid(C,q); add+=C.ov[q]; } }
      if(hiY&&tcur<B0+1e-7){ noteTight(I); if(!add&&nh<=2)add+=projsquares(C,I); }
      if(add) continue;
      if(!hiY&&tcur<B0+3e-7&&nh<6){nh++;force=true;continue;}   // near 1/50: solve exactly, with squares that vanish on the tight points
      if(sqdone<sqr&&tcur<B0+margin&&!hiY){ double A[32][32],ev[32],U_[32][32]; memcpy(A,I.Y,sizeof A); jacobi(A,ev,U_); int na=0;
        for(int q=0;q<k;q++)if(ev[q]<(fabs(tcur-B0)<1e-6?-1e-10:-1e-6)){double mx=0;for(int i=0;i<k;i++)mx=max(mx,fabs(U_[i][q]));vector<int>l(k);for(int i=0;i<k;i++)l[i]=(int)lround(U_[i][q]/mx*32);
          double s=0;for(int i=0;i<k;i++)for(int j=0;j<k;j++)s+=I.Y[i][j]*l[i]*l[j]; if(s<0){C.sq.push_back(l);na++;}}
        if(na){sqdone++;continue;} }
      if(status==3)continue; break;
    }
    if(verb>1){printf("status %d t=%g ti=%d x0=%g tau=%g\n",status,tcur,tpos(C),C.x[0],I.tau);for(int i=0;i<k;i++){for(int j=0;j<k;j++)printf("%.3f ",I.Y[i][j]);printf("\n");}}
    if(status==3) fprintf(stderr,"simplex iteration limit\n");
    if(status==1||status==2){leaves++; // optimise a little further: more slack means shorter exact numbers
      double sv=TARGET; TARGET=SLACKT; if(status==1){Cell K=C; int s2=simplex(K,400); if(K.Bi[tpos(K)*R+N]<=C.Bi[tpos(C)*R+N]&&s2!=2)C=move(K);} TARGET=sv; leaf(C,"L");continue;}
    static int split0=envi("SPLIT0",0); if((status==4||status==5)&&cells<=split0) status=0;   // the exact conversion failed for this cell: split it
    if(status==4){leaves++;tight++;leaf(C,"T");continue;}
    if(status==5){leaves++;tight++;leaf(C,"X",true);continue;}
    // branch
    vector<long long> h; 
    double bestsc=-1; int nb_=0;
    auto present=[&](const vector<long long>&z){ vector<long long> m=neg(z); for(auto&f:C.G)if(f.z==z||f.z==m)return true; return false; };
    if(SB==0) for(auto&c:bad){ if(nb_>=6)break; bool good=false; double a=over(c.T),b=under(c.T|1<<c.p);
      for(int side=0;side<2;side++){ double v=side?b:a; if(v<=1e-9)continue; vector<long long>z=side?hT(c.T|1<<c.p):neg(hT(c.T)); double lo=maxform(C,z); double dep=min(v,lo); if(dep<=1e-5||present(z)) continue; good=true;
        double sc=(tcur-c.v)*min(dep,0.08); if(sc>bestsc){bestsc=sc;h=z;} } nb_+=good; }
    else { // strong branching: simulate both children of the most promising hyperplanes for a few pivots
      struct HC{double sc;vector<long long>z;bool r;}; vector<HC> hc; set<int> seen; set<vector<long long>> seenf; int lim=0;
      for(auto&c:bad){ if(lim>=SBPOOL)break; double a=over(c.T),b=under(c.T|1<<c.p);
        for(int side=0;side<2;side++){ double v=side?b:a; if(v<=1e-9)continue; int U=side?(c.T|1<<c.p):c.T; if(!seen.insert(U).second)continue; vector<long long>z=side?hT(U):neg(hT(U)); double lo=maxform(C,z); double dep=min(v,lo); if(dep<=1e-5||present(z))continue; lim++; hc.push_back({(tcur-c.v)*min(dep,0.08),z,false}); }
      }
      stable_sort(hc.begin(),hc.end(),[](const HC&x,const HC&y){return x.sc>y.sc;}); if((int)hc.size()>SB)hc.resize(SB);
      auto child=[&](const vector<long long>&z,bool isr){ Cell K=C; for(auto&x:K.ov)if(x==0)x=-1; K.G.push_back(mk(z)); int add=0,tst=0; for(auto&c:bad){ if(++tst>40||add>=8)break; if(maxform(K,hT(c.T))<=1e-9&&maxform(K,neg(hT(c.T|1<<c.p)))<=1e-9){K.strats.push_back({c.T,c.p});add++;} } int st=simplex(K,SBPIV); double t=K.x[tpos(K)]; if(st==1||st==2)t=TARGET; return min(t,tcur); };
      double gap=tcur-TARGET;
      int stale=0;
      vector<HC> h0; // near equality: cuts through a tight point w0=W/D of the cell, so that the pieces stay cones with apex w0
      if(APEX&&tcur-B0<CCG){ double tot=0; for(int i=0;i<kb;i++)tot+=I.y[i]; vector<long long> W; long long Dn=0;
        for(int d:{10,20,30,40,60}){ vector<long long> v(k); long long s_=0; double far=0; for(int i=0;i<k;i++){v[i]=llround(d*I.y[i]/tot);if(i<kb)s_+=v[i];far=max(far,fabs(double(v[i])/d-I.y[i]/tot));} if(s_!=d||far>0.03)continue; bool in=true; for(auto&f:C.G){long long q=0;for(int i=0;i<k;i++)q+=f.z[i]*v[i]; if(q<0){in=false;break;}} if(in){W=v;Dn=d;break;} }
        if(Dn){ auto addh=[&](vector<long long> z,double sc){ long long g_=0; for(auto x:z)g_=__gcd(g_,x<0?-x:x); if(!g_)return; for(auto&x:z)x/=g_; if(present(z))return; double nz=mk(z).nrm; if(min(maxform(C,z),maxform(C,neg(z)))/nz<=1e-6)return; for(auto&x:h0)if(x.z==z||x.z==neg(z))return; h0.push_back({sc,z,true}); };
          double A[32][32],ev[32],U_[32][32]; for(int i=0;i<k;i++)for(int j=0;j<k;j++)A[i][j]=I.Y[i][j]-I.y[i]*I.y[j]/tot; jacobi(A,ev,U_); vector<int> od(k); for(int i=0;i<k;i++)od[i]=i; sort(od.begin(),od.end(),[&](int a,int b){return ev[a]>ev[b];});
          for(int a=0;a<8;a++){ int q=od[a]; if(ev[q]<1e-13)break; double sc=0; for(int i=0;i<k;i++)sc=max(sc,fabs(U_[i][q])); vector<long long> u(k),z(k); long long c0=0; for(int i=0;i<k;i++){u[i]=llround(U_[i][q]/sc*8);c0+=u[i]*W[i];} for(int i=0;i<k;i++)z[i]=Dn*u[i]-(i<kb?c0:0); addh(z,ev[q]); }
          vector<unsigned> cl; vector<int> sup; for(int i=0;i<kb;i++)if(W[i])sup.push_back(i); unsigned sm=0; for(int i:sup)sm|=1u<<i; vector<char> us(k,0);
          for(int i:sup)if(!us[i]){ unsigned m=0; for(int j:sup)if(!us[j]&&(na[i]&sm&~(na[j]))==0&&(na[j]&sm&~na[i])==0){m|=1u<<j;us[j]=1;} cl.push_back(m); }
          for(int i:sup)for(int j:sup)if(i<j){ vector<long long> z(k,0); z[i]=W[j]; z[j]=-W[i]; addh(z,1e-3); }
          for(size_t a=0;a<cl.size();a++)for(size_t b=0;b<cl.size();b++)if(a!=b){ long long wa=0,wb_=0; for(int i=0;i<k;i++){if(cl[a]>>i&1)wa+=W[i]; if(cl[b]>>i&1)wb_+=W[i];} vector<long long> z(k,0); for(int i=0;i<k;i++){if(cl[a]>>i&1)z[i]=wb_; if(cl[b]>>i&1)z[i]=-wa;} addh(z,1e-2); for(int o=0;o<kb;o++)if(!W[o]&&I.y[o]>1e-9){ auto z2=z; z2[o]=wb_; addh(z2,I.y[o]*1e-2); } }
          stable_sort(h0.begin(),h0.end(),[](const HC&x,const HC&y){return x.sc>y.sc;}); if((int)h0.size()>APEX)h0.resize(APEX); } }
      for(auto&x:hc){ if(++stale>SBLOOK)break; double d0=(tcur-child(x.z,x.r))/gap; if(max(d0,1e-4)<=bestsc)continue; double d1=(tcur-child(neg(x.z),x.r))/gap; double sc=max(d0,1e-4)*max(d1,1e-4); if(sc>bestsc){bestsc=sc;h=x.z;stale=0;} if(bestsc>0.9999)break; }
      if(bestsc<0.9999)for(auto&x:h0){ double d0=(tcur-child(x.z,x.r))/gap; if(max(d0,1e-4)<=bestsc)continue; double d1=(tcur-child(neg(x.z),x.r))/gap; double sc=max(d0,1e-4)*max(d1,1e-4); if(sc>bestsc){bestsc=sc;h=x.z;napex++;} if(bestsc>0.9999)break; }
      if(!h0.empty()&&!h.empty()&&bestsc<1.5e-8){ h=h0[0].z; } }
    if(h.empty()&&hardf&&tcur-B0<1e-4){ // leave the cell to the cubic certificates
      fprintf(hardf,"%s:",C.path.c_str()); for(size_t j=forms0;j<C.G.size();j++){ if(j>forms0)fprintf(hardf,";"); bool pos=C.path[j-forms0]=='0'; for(int i=0;i<k;i++)fprintf(hardf,"%s%lld",i?",":"",(long long)(pos?C.G[j].z[i]:-C.G[j].z[i])); } fprintf(hardf," %.12f",tcur); for(int i=0;i<k;i++)fprintf(hardf," %.7f",I.y[i]); fprintf(hardf,"\n"); fflush(hardf); nhard++; if(out)fprintf(out,"H %s\n",C.path.c_str()); continue; }
    if(h.empty()){ // spatial split through the pseudo-mean
      double A[32][32],ev[32],U_[32][32]; for(int i=0;i<k;i++)for(int j=0;j<k;j++)A[i][j]=I.Y[i][j]-I.y[i]*I.y[j]; jacobi(A,ev,U_); vector<int> od(k); for(int i=0;i<k;i++)od[i]=i; sort(od.begin(),od.end(),[&](int a,int b){return ev[a]>ev[b];});
      for(int att=0;att<2*k&&h.empty();att++){ int q=od[att/2]; double sc=0; for(int i=0;i<k;i++)sc=max(sc,fabs(U_[i][q])); vector<long long> u(k); for(int i=0;i<k;i++)u[i]=llround(U_[i][q]/sc*64);
        double hi=maxform(C,u), lo=-maxform(C,neg(u)); if(hi-lo<0.05) continue; // width (u has entries up to 64) of the cell in direction u (total weight 1)
        double m=0,sy=0; for(int i=0;i<k;i++){m+=u[i]*I.y[i];sy+=I.y[i];} m/=sy; if(att%2||m<lo+0.15*(hi-lo)||m>hi-0.15*(hi-lo)) m=(lo+hi)/2; // always a genuine cut
        vector<long long> z(k); for(int i=0;i<k;i++)z[i]=llround(8*(u[i]-m)); if(present(z))continue; if(min(maxform(C,z),maxform(C,neg(z)))<=1e-6)continue; h=z; }
      if(h.empty()&&!C.fresh){ C.fresh=true; initbasis(C); nfresh++; cells--; st.push_back(move(C)); continue; } // retry from a clean basis: the inherited one may be numerically bad
      if(h.empty()){ fprintf(stderr,"no cut found at %s\n",C.path.c_str()); done=false; break; } nspa++; }
    else nval++;
    if(verb){ printf("w="); for(int i=0;i<k;i++)printf("%.8f ",I.y[i]); printf(" h="); for(auto z:h)printf("%lld ",z); printf("\n"); }
    if(verb){fflush(stdout); if(out)fflush(out);}
    if(verb) printf("%ld d=%d open=%zu t=%.9f strats=%zu sq=%zu forms=%zu\n",cells,C.depth,st.size(),tcur,C.strats.size(),C.sq.size(),C.G.size());
    if(out){fprintf(out,"S %s ",C.path.empty()?"-":C.path.c_str());for(int i=0;i<k;i++)fprintf(out,"%s%lld",i?",":"",h[i]);fprintf(out,"\n");}
    // keep only squares in basis
    { vector<vector<int>> keep; for(auto&c:C.bas)if(c.type==3)keep.push_back(c.l); C.sq=keep; }
    C.fresh=false; for(auto&x:C.ov)if(x==0)x=-1; Cell D=C; C.depth++;D.depth++; C.path+="0"; D.path+="1"; C.G.push_back(mk(h)); D.G.push_back(mk(neg(h)));
    st.push_back(move(C)); st.push_back(move(D));
  }
  if(out){fprintf(out,"END orders=%zu done=%d cells=%ld leaves=%ld\n",OP.size(),done,cells,leaves);fclose(out);}
  printf("hard=%ld orders=%zu %s k=%d forms0=%zu done=%d cells=%ld leaves=%ld tight=%ld empty=%ld splits(valid=%ld spatial=%ld) maxdepth=%d apex=%ld open=%zu pivots=%lld repairfail=%ld resolves=%ld restarts=%ld time=%.1fs\n",nhard,OP.size(),g.c_str(),k,r.G.size(),done,cells,leaves,tight,empty,nval,nspa,maxd,napex,st.size(),pivots,nrep,nresolve,nfresh,el());
  if(getenv("TIM"))printf("smallLP %.1f/%ld simplex %.1f/%ld orders %.1f/%ld rankS %.1f/%ld tighten %.1f/%ld ratio %.1f/%ld refac %.1f/%ld\n",TT[0],TN[0],TT[1],TN[1],TT[2],TN[2],TT[3],TN[3],TT[4],TN[4],TT[5],TN[5],TT[6],TN[6]);
  return done?0:3;
}
