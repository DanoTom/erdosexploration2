// vegasearch.cpp -- fork of ../../src/cellsearch.cpp for the finite problem of ../README.md (Vega graphs of every index).
// Extra variables e_1..e_m of degree 2, quadratic constraints C_k(w,e)>=0 (column type 4), circular orders (type 5), slack e_k>=0 (type 6).
// Floating point; nothing here is trusted.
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
static int k,N,R,NQ,ne; static unsigned nb[20]; static double Ad[20][20];
static int idx[20][20]; static int pp[8],pq[8]; static unsigned pn[20],na[20]; static int pid[20][20]; static vector<vector<double>> QC; static double LAM=0.2;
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

static void colvec(const Cell&C,const Col&c,V&v){
  v.assign(R,0.0);
  if(c.type==0){ for(int i=0;i<k;i++)for(int j=i;j<k;j++) v[idx[i][j]]=(i==j)?1:2; }
  else if(c.type==1){ const V&p=C.G[c.a].c,&q=C.G[c.b].c; for(int i=0;i<k;i++){ v[idx[i][i]]=-p[i]*q[i]; for(int j=i+1;j<k;j++) v[idx[i][j]]=-(p[i]*q[j]+p[j]*q[i]); } }
  else if(c.type==2){
    int T=c.a,p=c.b<0?-1:c.b&31,var=c.b<0?0:c.b>>5; v[N]=1;
    if(T<0){ for(int i=0;i<k;i++)for(int j=i+1;j<k;j++) if(nb[i]>>j&1) v[idx[i][j]]=-0.25; for(int q=0;q<ne;q++)v[NQ+q]=-0.25; }
    else{
      for(int i=0;i<k;i++)if(T>>i&1)for(int j=i+1;j<k;j++)if((T>>j&1)&&(nb[i]>>j&1)) v[idx[i][j]]-=1;
      for(int u=0;u<k;u++) if((T>>u&1)&&(nb[p]>>u&1)) for(int j=0;j<k;j++) v[idx[u][j]]-= 0.5-((T>>j)&1);
      for(int w=0;w<2;w++){ int q=npart(p,w); if(q<0)continue; int u=pp[q]+pq[q]-p; if(!(T>>u&1))continue; int d=(var>>(4*w))&15; // theta*e_pu <= z*e+(rem-z*w_p)*w_u if theta>=z (d odd >=3; d=0: z=0) ; <= z*e if theta<=z (d even >=2; d=1: z=1)
        double z=d==0?0:d==1?1:ZT[d/2]/8.0; if(d==0||(d>=3&&d%2==1)){for(int j=0;j<k;j++) v[idx[u][j]]-= 0.5-((T>>j)&1); v[idx[u][p]]+=z;} v[NQ+q]-=z; }
      for(int q=0;q<ne;q++) if((T>>pp[q]&1)&&(T>>pq[q]&1)) v[NQ+q]-=1;
    }
  } else if(c.type==4){ for(int j=0;j<N;j++)v[j]=-QC[c.a][j]; }
  else if(c.type==5){ const auto&q=OP[c.a].col; for(int j=0;j<N;j++)v[j]=-q[j]; v[N]=1; }
  else if(c.type==6){ v[NQ+c.a]=-1; }
  else if(c.type==7){ for(int j=0;j<N;j++)v[j]=-CC[c.a].col[j]; }
  else { for(int i=0;i<k;i++)for(int j=i;j<k;j++) v[idx[i][j]]=-(double)c.l[i]*c.l[j]*((i==j)?1:2)/1024.0; }
}
static unordered_map<long long,int> SCix; static vector<V> SCP;
static const double* scol(const Cell&C,int T,int pv){ long long key=((long long)T<<20)^(pv+1); auto it=SCix.find(key); if(it!=SCix.end())return SCP[it->second].data(); Col z;z.type=2;z.a=T;z.b=pv; V v; colvec(C,z,v); SCix[key]=SCP.size(); SCP.push_back(v); return SCP.back().data(); }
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
struct YInfo{ double e[8]; double Y[20][20]; double y[20]; double tau; };
static void getY(const Cell&C,int ti,YInfo&I){ const double*y=&C.Bi[ti*R]; for(int i=0;i<k;i++)for(int j=i;j<k;j++)I.Y[i][j]=I.Y[j][i]=y[idx[i][j]]; I.tau=y[N]; for(int q=0;q<ne;q++)I.e[q]=y[NQ+q]; for(int i=0;i<k;i++){I.y[i]=0;for(int j=0;j<k;j++)I.y[i]+=I.Y[i][j];} }

static double CCW=getenv("CCW")?atof(getenv("CCW")):1.0, CCG=getenv("CCG")?atof(getenv("CCG")):2e-4;
static int SB=envi("SB",20),SBPOOL=envi("SBPOOL",40),SBPIV=envi("SBPIV",100),SBLOOK=envi("SBLOOK",5);
static double TARGET=0.02-2e-6, SLACKT=getenv("SLACKT")?atof(getenv("SLACKT")):0.0198;
static int ccvalid(const Cell&C,int q){ for(auto&f:CC[q].f){ V c(k); for(int i=0;i<k;i++)c[i]=-(double)f[i]; if(SmallLP::solve(C.G,c)>1e-9)return 0; } return 1; }
static int ordvalid(const Cell&C,int q){ V c(k); for(int i=0;i<k;i++)c[i]=-(double)OP[q].val[i]; return SmallLP::solve(C.G,c)<=1e-9; }
// triple (A,B,D) of one level block: with A<=q D and B<=s D on the cell:  (AB-e_AB)+q(BD-e_BD)+s(DA-e_DA) >= AB
static vector<array<int,2>> GV; static map<array<int,4>,int> CCix;
static int maxratio(const Cell&C,int A,int D){ Tm tm(5); int lo=0,hi=GV.size(); V c(k,0.0); while(lo<hi){int m=(lo+hi)/2; c[A]=GV[m][1];c[D]=-GV[m][0]; if(SmallLP::solve(C.G,c)<=1e-9)hi=m;else lo=m+1;} return lo<(int)GV.size()?lo:-1; }
static int addcc(int j,int K,int g,int h){ array<int,4> id{j,K,g,h}; auto it=CCix.find(id); if(it!=CCix.end())return it->second;
  int q0=3*j+K,q1=3*j+(K+1)%3,q2=3*j+(K+2)%3; int A=pp[q0],B=pq[q0],D=pq[q1]; double q=double(GV[g][0])/GV[g][1],s_=double(GV[h][0])/GV[h][1]; CCon c; c.col.assign(N,0.0); c.col[idx[B][D]]=q; c.col[idx[D][A]]=s_; c.col[NQ+q0]=-1; c.col[NQ+q1]=-q; c.col[NQ+q2]=-s_; double m=max(1.0,max(q,s_)); for(auto&x:c.col)x/=m; c.nrm=1/m;
  vector<long long> f(k,0); f[D]=GV[g][0]; f[A]=-GV[g][1]; c.f.push_back(f); vector<long long> f2(k,0); f2[D]=GV[h][0]; f2[B]=-GV[h][1]; c.f.push_back(f2); c.id[0]=j;c.id[1]=K;c.id[2]=g;c.id[3]=h; CC.push_back(c); return CCix[id]=CC.size()-1; }
static int gencc(Cell&C){ int add=0; if(C.ccdone)return 0; C.ccdone=true; for(int j=0;j<ne/3;j++)for(int K=0;K<3;K++){ int A=pp[3*j+K],B=pq[3*j+K],D=pq[3*j+(K+1)%3]; int g=maxratio(C,A,D); if(g<0)continue; int h=maxratio(C,B,D); if(h<0)continue; int q=addcc(j,K,g,h); C.cv.resize(CC.size(),0); if(C.cv[q]!=1){C.cv[q]=1;add++;} } return add; }
// simplex over products/strategies/squares ; returns status 0 optimal, 1 reached target, 2 unbounded, 3 iteration limit
static int simplex(Cell&C,int maxit){ Tm tm(1);
  int since=0; bool st=false; int m=C.G.size(); vector<double> GY(m*k); YInfo I; int ti=tpos(C);
  for(int it=0;it<maxit;it++){
    if(C.x[ti]<TARGET) return 1;
    getY(C,ti,I);
    for(int a=0;a<m;a++)for(int j=0;j<k;j++){double s=0;for(int i=0;i<k;i++)s+=C.G[a].c[i]*I.Y[i][j];GY[a*k+j]=s;}
    bool near=fabs(C.x[ti]-0.02)<1e-6; double best=near?-1e-11:-1e-8; Col c; c.type=-1;
    for(int a=0;a<m;a++)for(int b=a;b<m;b++){double s=0;const double*g=&GY[a*k];const double*h=C.G[b].c.data();for(int j=0;j<k;j++)s+=g[j]*h[j]; if(s<best){best=s;c.type=1;c.a=a;c.b=b;}}
    for(auto&sp:C.strats){ Col z;z.type=2;z.a=sp.first;z.b=sp.second; const double*v=scol(C,z.a,z.b); const double*y=&C.Bi[ti*R]; double s=0;for(int j=0;j<R;j++)s-=y[j]*v[j]; if(s*3<best){best=s*3;c=z;} }
    for(size_t q=0;q<C.sq.size();q++){ double s=0; auto&l=C.sq[q]; for(int i=0;i<k;i++){double u=0;for(int j=0;j<k;j++)u+=I.Y[i][j]*l[j];s+=u*l[i];} s/=1024.0; if(s<best){best=s;c.type=3;c.l=l;} }
    {const double*y=&C.Bi[ti*R]; for(size_t q=0;q<QC.size();q++){double s=0;for(int j=0;j<N;j++)s+=y[j]*QC[q][j]; if(s<best){best=s;c.type=4;c.a=q;}} for(int q=0;q<ne;q++)if(y[NQ+q]<best){best=y[NQ+q];c.type=6;c.a=q;}
     C.cv.resize(CC.size(),0); for(size_t q=0;q<CC.size();q++){ if(C.cv[q]!=1)continue; double s=0;for(int j=0;j<N;j++)s+=y[j]*CC[q].col[j]; if(s<best){ {best=s;c.type=7;c.a=q;} } }
     C.ov.resize(OP.size(),-1); for(size_t q=0;q<OP.size();q++){ if(C.ov[q]==0)continue; double s=-y[N];for(int j=0;j<N;j++)s+=y[j]*OP[q].col[j]; if(s*3<best){ if(C.ov[q]<0)C.ov[q]=ordvalid(C,q); if(C.ov[q]==1){best=s*3;c.type=5;c.a=q;} } } }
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
    for(auto&sp:C.strats){Col u;u.type=2;u.a=sp.first;u.b=sp.second;const double*vv=scol(C,u.a,u.b);double s=0,q=0;for(int j=0;j<R;j++){s-=C.Bi[ti*R+j]*vv[j];q+=z[j]*vv[j];}tr(s,q,u);}
    for(auto&l:C.sq){Col u;u.type=3;u.l=l;colvec(C,u,v);double s=0,q=0;for(int j=0;j<R;j++){s-=C.Bi[ti*R+j]*v[j];q+=z[j]*v[j];}tr(s,q,u);}
    {const double*y=&C.Bi[ti*R]; auto lin=[&](const double*q,int ty,int a,double nr){double s=-nr*y[N],t=-nr*z[N];for(int j=0;j<N;j++){s+=y[j]*q[j];t+=z[j]*q[j];} Col u;u.type=ty;u.a=a;tr(s,-t,u);};
     for(size_t q=0;q<QC.size();q++)lin(QC[q].data(),4,q,0); for(size_t q=0;q<OP.size()&&q<C.ov.size();q++)if(C.ov[q]==1)lin(OP[q].col.data(),5,q,1); for(size_t q=0;q<CC.size()&&q<C.cv.size();q++)if(C.cv[q]==1)lin(CC[q].col.data(),7,q,0); for(int q=0;q<ne;q++){Col u;u.type=6;u.a=q;tr(y[NQ+q],-z[NQ+q],u);} }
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


static int APEX=envi("APEX",30); static long napex=0;
static vector<vector<long long>> conds(int T,int pv){ vector<vector<long long>> r; int p=pv&31; for(int g=0;g<2;g++){ int d=pv>>(5+4*g)&15; if(d<2)continue; vector<long long> z(k); long long g_=0; for(int i=0;i<k;i++){ z[i]=8*(1-2*(long long)((T>>i)&1))-(i==p?2*ZT[d/2]:0); if(d%2==0)z[i]=-z[i]; g_=__gcd(g_,z[i]<0?-z[i]:z[i]); } for(auto&x:z)x/=g_; r.push_back(z); } return r; } // forms that must be >=0
static bool midok(const Cell&C,int T,int pv){ if(!(pv>>5&0xEE))return true; for(auto&z:conds(T,pv))if(maxform(C,neg(z))>1e-9)return false; return true; }
struct Cand{double v;int T,p;};
static int PN[20][2];
static int FINE=envi("FINE",2);
static void rankS(const YInfo&I,double lim,vector<Cand>&out,double*wbar){ Tm tm(3);
  int F=1<<k; static vector<double> e,w,M; e.resize(F);w.resize(F);M.resize((size_t)F*k);
  double s=0; for(int i=0;i<k;i++){wbar[i]=max(0.0,I.y[i]);s+=wbar[i];} for(int i=0;i<k;i++)wbar[i]/=s;
  e[0]=0;w[0]=0;for(int j=0;j<k;j++)M[j]=0; out.clear();
  for(int T=0;T<F;T++){
    if(T){int v=__builtin_ctz(T);int S=T&(T-1); w[T]=w[S]+wbar[v]; double q=0; unsigned x=S&nb[v]; while(x){int u=__builtin_ctz(x);x&=x-1;q+=I.Y[u][v];} x=S&pn[v]; while(x){int u=__builtin_ctz(x);x&=x-1;q+=I.e[pid[u][v]];} e[T]=e[S]+q; double*a=&M[(size_t)T*k];double*b=&M[(size_t)S*k];for(int j=0;j<k;j++)a[j]=b[j]+I.Y[v][j];}
    if(w[T]>0.5+1e-9) continue;
    if(e[T]>lim+0.02) continue;
    double*a=&M[(size_t)T*k];
    for(int p=0;p<k;p++)if(!(T>>p&1)&&w[T]+wbar[p]>=0.5-1e-9){ double v=e[T]; unsigned x=T&nb[p]; while(x){int u=__builtin_ctz(x);x&=x-1;v+=0.5*I.y[u]-a[u];}
      double vv[4]={v,v,v,v}; int va[4]={0,0,0,0}; double th=min(1.0,max(0.0,(0.5-w[T])/max(wbar[p],1e-300)));
      for(int g=0;g<2;g++){ int q=PN[p][g]; if(q<0)continue; int u=pp[q]+pq[q]-p; if(!(T>>u&1))continue; double A=0.5*I.y[u]-a[u],B=I.e[q],D=I.Y[p][u];
        double bv=min(A,B); int bd=A<=B?0:1; vv[0]+=bv; va[0]|=bd<<(4*g);
        for(int L=1;L<=FINE;L++){ double lo=0,hi=1; int dl=0,dh=1; int nz=L==1?1:L==2?3:5; for(int t=1;t<=nz;t++){ double z=ZT[t]/8.0; if(z<=th&&z>lo){lo=z;dl=2*t+1;} if(z>=th&&z<hi){hi=z;dh=2*t;} }
          double c1=lo*B+A-lo*D,c2=hi*B; double c=min(c1,c2); if(c<bv-1e-13){bv=c;bd=c1<=c2?dl:dh;} vv[L]+=bv; va[L]|=bd<<(4*g); } }
      for(int L=0;L<=FINE;L++) if(vv[L]<lim&&(L==0||va[L]!=va[L-1])) out.push_back({vv[L],T,p|va[L]<<5}); }
  }
  sort(out.begin(),out.end(),[](const Cand&a,const Cand&b){return a.v<b.v;});
}
// ---- circular orders: value of S^2/50+LAM*q(o) on the pseudo-moments
static inline int fA(int i,int j){ return pid[i][j]>=0? (pp[pid[i][j]]==i?2+pid[i][j]:1) : (nb[i]>>j&1); }
static int freeset(const vector<int>&o,const double*w){ unsigned in=0,ng=0; for(int x:o){in|=1u<<x;ng|=na[x];} double b=0;int bs=0; vector<int> f; for(int z=0;z<k;z++)if(!(in>>z&1)&&!(ng>>z&1))f.push_back(z);
  int n=f.size(); if(n>10)n=10; for(int S=1;S<(1<<n);S++){double t=0;unsigned m=0,g=0;for(int i=0;i<n;i++)if(S>>i&1){t+=w[f[i]];m|=1u<<f[i];g|=na[f[i]];} if(!(m&g)&&t>b+1e-12){b=t;bs=m;}} return bs; }
static void ordcol(const vector<int>&o,int O,vector<double>&c){ c.assign(N,0.0); for(int i=0;i<k;i++)for(int j=i;j<k;j++)c[idx[i][j]]=(i==j?1:2)*B0; int m=o.size();
  for(int i:o){ for(int j=0;j<k;j++)c[idx[i][j]]+=LAM*.3; for(int j=0;j<k;j++)if(O>>j&1)c[idx[i][j]]-=LAM; }
  for(int i=0;i<m;i++){ int p=o[i]; c[idx[p][p]]-=LAM*.5; for(int d=1;d<m;d++){ int j=o[(i+d)%m]; bool st=false;int part=-1; for(int e=0;e<d;e++){int a=fA(o[(i+e)%m],j); if(a==1||(a>=2&&e)){st=true;break;} if(a>=2)part=a-2;} if(st)break; c[idx[p][j]]-=LAM; if(part>=0){c[NQ+part]+=LAM;break;} } } }
static double ordval(const vector<int>&o,int O,const YInfo&I){ int m=o.size(); double s=0; for(int i:o){ s+=.3*I.y[i]; for(int j=0;j<k;j++)if(O>>j&1)s-=I.Y[i][j]; }
  for(int i=0;i<m;i++){ int p=o[i]; s-=.5*I.Y[p][p]; for(int d=1;d<m;d++){ int j=o[(i+d)%m]; bool st=false;int part=-1; for(int e=0;e<d;e++){int a=fA(o[(i+e)%m],j); if(a==1||(a>=2&&e)){st=true;break;} if(a>=2)part=a-2;} if(st)break; s-=I.Y[p][j]; if(part>=0){s+=I.e[part];break;} } } return s; }
static int ONS=envi("ONS",12),OFAIL=envi("OFAIL",250); static set<pair<vector<int>,int>> Oseen; static int nfixed=8;
static int findorders(const YInfo&I,double lim){ Tm tm(2); // returns number of new pool orders with value < lim
  double w[20]; double st=0; for(int i=0;i<k;i++){w[i]=max(0.0,I.y[i]);st+=w[i];} int add=0; vector<pair<double,int>> pr; double Yt=0; for(int i=0;i<k;i++)Yt+=I.y[i];
  for(size_t q=0;q<OP.size();q++)pr.push_back({ordval(OP[q].o,OP[q].O,I),(int)q}); sort(pr.begin(),pr.end());
  for(int it=0;it<ONS;it++){ vector<int> v; if(it<ONS/3&&it<(int)pr.size()) v=OP[pr[it].second].o; else { vector<int> b; for(int i=nfixed;i<k;i++)b.push_back(i); // natural order X_0..X_l of each class, classes R,T,U
        for(int i:b)if(w[i]>1e-9)v.push_back(i); for(int i=0;i<nfixed;i++)if(w[i]>1e-9&&rng()%3)v.insert(v.begin()+rng()%(v.size()+1),i); }
    if(v.empty())continue; int O=freeset(v,w); double cur=ordval(v,O,I); int fail=0;
    while(fail<OFAIL){ auto u=v; int t=rng()%10; if(t<7&&u.size()>1){int i=rng()%u.size();int x=u[i];u.erase(u.begin()+i);u.insert(u.begin()+rng()%(u.size()+1),x);} else if(t<8&&u.size()>1)swap(u[rng()%u.size()],u[rng()%u.size()]); else {int z=rng()%k; auto f=find(u.begin(),u.end(),z); if(f==u.end())u.insert(u.begin()+rng()%(u.size()+1),z); else if(u.size()>1)u.erase(f);}
      int O2=freeset(u,w); double q=ordval(u,O2,I); if(q<cur-1e-13){cur=q;v=u;O=O2;fail=0;} else {if(q<cur+1e-13){v=u;O=O2;} fail++;} }
    if(B0*Yt+LAM*cur<lim){ auto mi=min_element(v.begin(),v.end()); rotate(v.begin(),mi,v.end()); if(Oseen.insert({v,O}).second){ Ord q; q.o=v;q.O=O;ordcol(v,O,q.col); q.val.assign(k,-1); for(int i:v)q.val[i]=1; for(int i=0;i<k;i++)if(O>>i&1)q.val[i]=1; OP.push_back(q); add++; } } }
  return add; }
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
  for(int i=0;i<k;i++)for(int j=i;j<k;j++)if(!(i==eu&&j==ev)){Col c;c.type=1;c.a=i;c.b=j;C.bas.push_back(c);} for(int q=0;q<ne;q++){Col c;c.type=4;c.a=q;C.bas.push_back(c);} refactor(C);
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
static FILE*out=nullptr; static vector<double> QCn;
static void dumpForm(const Form&f){for(int i=0;i<k;i++)fprintf(out,"%s%lld",i?",":"",f.z[i]);}
static void leaf(const Cell&C,const char*tag){
  if(!out)return; fprintf(out,"%s %s %d %d",tag,C.path.empty()?"-":C.path.c_str(),(int)C.G.size(),0); fprintf(out,"\n");
  // basis columns with float values, in original integer forms
  for(int i=0;i<R;i++){const Col&c=C.bas[i];double x=0; x=C.Bi[i*R+N]; // unperturbed solution (b=e_N)
    if(c.type==0)fprintf(out,"t %.12g\n",x);
    else if(c.type==1)fprintf(out,"c %d %d %.12g\n",c.a,c.b,x/(C.G[c.a].nrm*C.G[c.b].nrm));
    else if(c.type==4)fprintf(out,"h %d %.12g\n",c.a,x*QCn[c.a]);
    else if(c.type==6)fprintf(out,"z %d %.12g\n",c.a,x);
    else if(c.type==7){ const CCon&q=CC[c.a]; fprintf(out,"m %d %d %d %d %d %d %.12g",q.id[0],q.id[1],GV[q.id[2]][0],GV[q.id[2]][1],GV[q.id[3]][0],GV[q.id[3]][1],x*q.nrm); for(auto&fz:q.f){ V f(k); for(int i=0;i<k;i++)f[i]=-(double)fz[i]; vector<int> bs; double v=SmallLP::solve(C.G,f,&bs); fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); } fprintf(out,"\n"); }
    else if(c.type==5){ const Ord&q=OP[c.a]; fprintf(out,"o %d ",q.O); for(size_t i=0;i<q.o.size();i++)fprintf(out,"%s%d",i?",":"",q.o[i]); fprintf(out," %.12g",x); V f(k); for(int i=0;i<k;i++)f[i]=-(double)q.val[i]; vector<int> bs; double v=SmallLP::solve(C.G,f,&bs); fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); fprintf(out,"\n"); }
    else if(c.type==2){fprintf(out,"s %d %d %.12g",c.a,c.b,x);
      if(c.a>=0){ // bases of the two small LPs that prove validity of (T,p) on the cell
        for(int sd=0;sd<2;sd++){ V f(k); unsigned U=sd?(c.a|1u<<(c.b&31)):c.a; for(int i=0;i<k;i++)f[i]=(sd?-1:1)*(2*(int)((U>>i)&1)-1); vector<int> bs; double v=SmallLP::solve(C.G,f,&bs);
          fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); } }
      if(c.a>=0)for(auto&z:conds(c.a,c.b)){ V f(k); for(int i=0;i<k;i++)f[i]=-(double)z[i]; vector<int> bs; double v=SmallLP::solve(C.G,f,&bs); fprintf(out," %.3g ",v); for(size_t i=0;i<bs.size();i++)fprintf(out,"%s%d",i?",":"",bs[i]); }
      fprintf(out,"\n"); }
    else {fprintf(out,"q ");for(int j=0;j<k;j++)fprintf(out,"%s%d",j?",":"",c.l[j]);fprintf(out," %.12g\n",x/1024.0);}
  } fprintf(out,"e\n");
}
int main(int argc,char**argv){
  // args: g6 maxcells timelimit outfile [prefix] [sqrounds]
  string g=argv[1]; long maxc=atol(argv[2]); double tl=atof(argv[3]); if(argc>4&&strcmp(argv[4],"-"))out=fopen(argv[4],"w");
  int sqr=argc>5?atoi(argv[5]):25; double margin=argc>6?atof(argv[6]):0.004; bool sym=argc>7?atoi(argv[7]):0; int verb=argc>8?atoi(argv[8]):0;
  ifstream mf(g); int nf,nq; mf>>k>>ne>>nf>>nq; memset(pid,-1,sizeof pid); for(int i=0;i<k;i++)for(int j=0;j<k;j++){int x;mf>>x;if(x)nb[i]|=1u<<j;} for(int i=0;i<k;i++)na[i]=nb[i];
  for(int q=0;q<ne;q++){mf>>pp[q]>>pq[q]; pid[pp[q]][pq[q]]=pid[pq[q]][pp[q]]=q; pn[pp[q]]|=1u<<pq[q]; pn[pq[q]]|=1u<<pp[q]; na[pp[q]]|=1u<<pq[q]; na[pq[q]]|=1u<<pp[q];}
  NQ=0;for(int i=0;i<k;i++)for(int j=i;j<k;j++)idx[i][j]=idx[j][i]=NQ++; N=NQ+ne; R=N+1; if(getenv("LAM"))LAM=atof(getenv("LAM"));
  Cell r; for(int q=0;q<nf;q++){vector<long long>z(k);for(auto&x:z)mf>>x;r.G.push_back(mk(z));}
  for(int q=0;q<nq;q++){vector<double> c(N);double m=0;for(auto&x:c){mf>>x;m=max(m,fabs(x));}for(auto&x:c)x/=m;QC.push_back(c);QCn.push_back(1/m);} if(!mf){fprintf(stderr,"bad model\n");return 2;}
  for(int p=0;p<k;p++)for(int g=0;g<2;g++)PN[p][g]=npart(p,g);
  for(int q=0;q<ne;q+=3) if(pp[q+1]!=pq[q]||pp[q+2]!=pq[q+1]||pq[q+2]!=pp[q]){fprintf(stderr,"triple order\n");return 2;}
  { map<double,array<int,2>> fr; int DEN=envi("DEN",30); for(int d=1;d<=DEN;d++)for(int n=1;n<=8*d;n++)if(double(n)/d>=0.12&&double(n)/d<=8){double v=double(n)/d; if(!fr.count(v))fr[v]={n,d};} double sp=getenv("GSP")?atof(getenv("GSP")):1.008,last=0; for(auto&x:fr)if(x.first>=last*sp){GV.push_back(x.second);last=x.first;} }
  if(out){fprintf(out,"G %s %d sym=%d codes=4\n",g.c_str(),k,sym);for(auto&f:r.G){fprintf(out,"g ");dumpForm(f);fprintf(out,"\n");}}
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
        vector<long long>h; stringstream ss(one); string tok; while(getline(ss,tok,','))h.push_back(atoll(tok.c_str()));
        if((int)h.size()!=k){fprintf(stderr,"bad sub\n");return 2;}
        r.G.push_back(mk(path[d]=='0'?h:neg(h))); }
      r.path=path; r.depth=path.size(); initbasis(r); if(getenv("BFSN")){bfsN=atol(getenv("BFSN"));dumpf=getenv("BFSF");} } }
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
      if(t0x<=B0+1e-11){ Cell K; if(tighten(C,K)){C=move(K);status=4;break;} nrep++; }
      getY(C,ti,I); double teps=fabs(tcur-B0)<1e-6?1e-10:1e-7; rankS(I,tcur-teps,cd,wb); int add=0,chk=0; bad.clear();
      for(auto&c:cd){ if(++chk>3000)break; bool have=false;for(auto&q:C.strats)if(q.first==c.T&&q.second==c.p)have=true; if(have)continue;
        if(over(c.T)<=1e-9&&under(c.T|1<<(c.p&31))<=1e-9&&midok(C,c.T,c.p)){C.strats.push_back({c.T,c.p});if(++add>=8)break;}
        else if(bad.size()<600) bad.push_back(c); }
      if(!add&&!C.ccdone) add+=gencc(C);
      size_t o0=OP.size(); if(ONS&&findorders(I,tcur-teps)){ C.ov.resize(OP.size(),-1); for(size_t q=o0;q<OP.size();q++){ C.ov[q]=ordvalid(C,q); add+=C.ov[q]; } }
      if(add) continue;
      if(sqdone<sqr&&tcur<B0+margin){ double A[20][20],ev[20],U_[20][20]; memcpy(A,I.Y,sizeof A); jacobi(A,ev,U_); int na=0;
        for(int q=0;q<k;q++)if(ev[q]<(fabs(tcur-B0)<1e-6?-1e-10:-1e-6)){double mx=0;for(int i=0;i<k;i++)mx=max(mx,fabs(U_[i][q]));vector<int>l(k);for(int i=0;i<k;i++)l[i]=(int)lround(U_[i][q]/mx*32);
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
    if(SB==0) for(auto&c:bad){ if(nb_>=6)break; bool good=false; double a=over(c.T),b=under(c.T|1<<(c.p&31));
      for(int side=0;side<2;side++){ double v=side?b:a; if(v<=1e-9)continue; vector<long long>z=side?hT(c.T|1<<(c.p&31)):neg(hT(c.T)); double lo=maxform(C,z); double dep=min(v,lo); if(dep<=1e-5||present(z)) continue; good=true;
        double sc=(tcur-c.v)*min(dep,0.08); if(sc>bestsc){bestsc=sc;h=z;} } nb_+=good; }
    else { // strong branching: simulate both children of the most promising hyperplanes for a few pivots
      struct HC{double sc;vector<long long>z;bool r;}; vector<HC> hc; set<int> seen; set<vector<long long>> seenf; int lim=0;
      for(auto&c:bad){ if(lim>=SBPOOL)break; double a=over(c.T),b=under(c.T|1<<(c.p&31));
        for(int side=0;side<2;side++){ double v=side?b:a; if(v<=1e-9)continue; int U=side?(c.T|1<<(c.p&31)):c.T; if(!seen.insert(U).second)continue; vector<long long>z=side?hT(U):neg(hT(U)); double lo=maxform(C,z); double dep=min(v,lo); if(dep<=1e-5||present(z))continue; lim++; hc.push_back({(tcur-c.v)*min(dep,0.08),z,false}); }
        for(auto&z:conds(c.T,c.p)){ if(!seenf.insert(z).second)continue; double dep=min(maxform(C,z),maxform(C,neg(z))); if(dep>1e-5&&!present(z)){lim++;hc.push_back({(tcur-c.v)*min(dep,0.08),z,false});} } }
      for(int j=0;j<ne/3;j++){ int b[3]={pp[3*j],pp[3*j+1],pp[3*j+2]}; double x[3]; for(int i=0;i<3;i++)x[i]=max(1e-9,I.y[b[i]]); double viol=(I.e[3*j]*x[2]+I.e[3*j+1]*x[0]+I.e[3*j+2]*x[1]-2*x[0]*x[1]*x[2])/max(x[0],max(x[1],x[2])); if(viol<1e-8)continue;
        for(int i=0;i<3;i++){ int A=b[i],D=b[(i+1)%3]; double r=x[i]/x[(i+1)%3]; int g=0; while(g<(int)GV.size()&&double(GV[g][0])/GV[g][1]<r)g++; // bracket the current ratio
          for(int dir=0;dir<2;dir++){ int q=dir?g:g-1; for(int step=0;step<8&&q>=0&&q<(int)GV.size();step++,q+=dir?1:-1){ vector<long long> f(k,0); f[D]=GV[q][0]; f[A]=-GV[q][1]; double dep=min(maxform(C,f),maxform(C,neg(f)))/GV[q][1]; if(dep<=1e-6||present(f))continue; hc.push_back({(tcur-B0<CCG?10*CCW:CCW)*viol*min(dep*4,0.08),f,true}); break; } } } }
      stable_sort(hc.begin(),hc.end(),[](const HC&x,const HC&y){return x.sc>y.sc;}); if((int)hc.size()>SB)hc.resize(SB);
      auto child=[&](const vector<long long>&z,bool isr){ Cell K=C; for(auto&x:K.ov)if(x==0)x=-1; K.ccdone=false; K.G.push_back(mk(z)); if(isr)gencc(K); int add=0,tst=0; for(auto&c:bad){ if(++tst>40||add>=8)break; if(maxform(K,hT(c.T))<=1e-9&&maxform(K,neg(hT(c.T|1<<(c.p&31))))<=1e-9&&midok(K,c.T,c.p)){K.strats.push_back({c.T,c.p});add++;} } int st=simplex(K,SBPIV); double t=K.x[tpos(K)]; if(st==1||st==2)t=TARGET; return min(t,tcur); };
      double gap=tcur-TARGET;
      int stale=0;
      vector<HC> h0; // near equality: cuts through a tight point w0=W/D of the cell, so that the pieces stay cones with apex w0
      if(APEX&&tcur-B0<CCG){ double tot=0; for(int i=0;i<k;i++)tot+=I.y[i]; vector<long long> W; long long Dn=0;
        for(int d:{10,20,30,40,60}){ vector<long long> v(k); long long s_=0; double far=0; for(int i=0;i<k;i++){v[i]=llround(d*I.y[i]/tot);s_+=v[i];far=max(far,fabs(double(v[i])/d-I.y[i]/tot));} if(s_!=d||far>0.03)continue; bool in=true; for(auto&f:C.G){long long q=0;for(int i=0;i<k;i++)q+=f.z[i]*v[i]; if(q<0){in=false;break;}} if(in){W=v;Dn=d;break;} }
        if(Dn){ auto addh=[&](vector<long long> z,double sc){ long long g_=0; for(auto x:z)g_=__gcd(g_,x<0?-x:x); if(!g_)return; for(auto&x:z)x/=g_; if(present(z))return; double nz=mk(z).nrm; if(min(maxform(C,z),maxform(C,neg(z)))/nz<=1e-6)return; for(auto&x:h0)if(x.z==z||x.z==neg(z))return; h0.push_back({sc,z,true}); };
          double A[20][20],ev[20],U_[20][20]; for(int i=0;i<k;i++)for(int j=0;j<k;j++)A[i][j]=I.Y[i][j]-I.y[i]*I.y[j]/tot; jacobi(A,ev,U_); vector<int> od(k); for(int i=0;i<k;i++)od[i]=i; sort(od.begin(),od.end(),[&](int a,int b){return ev[a]>ev[b];});
          for(int a=0;a<8;a++){ int q=od[a]; if(ev[q]<1e-13)break; double sc=0; for(int i=0;i<k;i++)sc=max(sc,fabs(U_[i][q])); vector<long long> u(k),z(k); long long c0=0; for(int i=0;i<k;i++){u[i]=llround(U_[i][q]/sc*8);c0+=u[i]*W[i];} for(int i=0;i<k;i++)z[i]=Dn*u[i]-c0; addh(z,ev[q]); }
          vector<unsigned> cl; vector<int> sup; for(int i=0;i<k;i++)if(W[i])sup.push_back(i); unsigned sm=0; for(int i:sup)sm|=1u<<i; vector<char> us(k,0);
          for(int i:sup)if(!us[i]){ unsigned m=0; for(int j:sup)if(!us[j]&&(na[i]&sm&~(na[j]))==0&&(na[j]&sm&~na[i])==0){m|=1u<<j;us[j]=1;} cl.push_back(m); }
          for(int i:sup)for(int j:sup)if(i<j){ vector<long long> z(k,0); z[i]=W[j]; z[j]=-W[i]; addh(z,1e-3); }
          for(size_t a=0;a<cl.size();a++)for(size_t b=0;b<cl.size();b++)if(a!=b){ long long wa=0,wb_=0; for(int i=0;i<k;i++){if(cl[a]>>i&1)wa+=W[i]; if(cl[b]>>i&1)wb_+=W[i];} vector<long long> z(k,0); for(int i=0;i<k;i++){if(cl[a]>>i&1)z[i]=wb_; if(cl[b]>>i&1)z[i]=-wa;} addh(z,1e-2); for(int o=0;o<k;o++)if(!W[o]&&I.y[o]>1e-9){ auto z2=z; z2[o]=wb_; addh(z2,I.y[o]*1e-2); } }
          stable_sort(h0.begin(),h0.end(),[](const HC&x,const HC&y){return x.sc>y.sc;}); if((int)h0.size()>APEX)h0.resize(APEX); } }
      for(auto&x:hc){ if(++stale>SBLOOK)break; double d0=(tcur-child(x.z,x.r))/gap; if(max(d0,1e-4)<=bestsc)continue; double d1=(tcur-child(neg(x.z),x.r))/gap; double sc=max(d0,1e-4)*max(d1,1e-4); if(sc>bestsc){bestsc=sc;h=x.z;stale=0;} if(bestsc>0.9999)break; }
      if(bestsc<0.9999)for(auto&x:h0){ double d0=(tcur-child(x.z,x.r))/gap; if(max(d0,1e-4)<=bestsc)continue; double d1=(tcur-child(neg(x.z),x.r))/gap; double sc=max(d0,1e-4)*max(d1,1e-4); if(sc>bestsc){bestsc=sc;h=x.z;napex++;} if(bestsc>0.9999)break; }
      if(!h0.empty()&&!h.empty()&&bestsc<1.5e-8){ h=h0[0].z; } }
    if(h.empty()&&!C.fresh){ C.fresh=true; initbasis(C); nfresh++; cells--; st.push_back(move(C)); continue; } // first retry from a clean basis: the inherited one may be numerically bad
    if(h.empty()&&hardf&&tcur-B0<1e-4){ // leave the cell to the cubic certificates
      fprintf(hardf,"%s:",C.path.c_str()); for(size_t j=forms0;j<C.G.size();j++){ if(j>forms0)fprintf(hardf,";"); bool pos=C.path[j-forms0]=='0'; for(int i=0;i<k;i++)fprintf(hardf,"%s%lld",i?",":"",(long long)(pos?C.G[j].z[i]:-C.G[j].z[i])); } fprintf(hardf," %.12f",tcur); for(int i=0;i<k;i++)fprintf(hardf," %.7f",I.y[i]); fprintf(hardf,"\n"); fflush(hardf); nhard++; if(out)fprintf(out,"H %s\n",C.path.c_str()); continue; }
    if(h.empty()){ // spatial split through the pseudo-mean
      double A[20][20],ev[20],U_[20][20]; for(int i=0;i<k;i++)for(int j=0;j<k;j++)A[i][j]=I.Y[i][j]-I.y[i]*I.y[j]; jacobi(A,ev,U_); vector<int> od(k); for(int i=0;i<k;i++)od[i]=i; sort(od.begin(),od.end(),[&](int a,int b){return ev[a]>ev[b];});
      for(int att=0;att<2*k&&h.empty();att++){ int q=od[att/2]; double sc=0; for(int i=0;i<k;i++)sc=max(sc,fabs(U_[i][q])); vector<long long> u(k); for(int i=0;i<k;i++)u[i]=llround(U_[i][q]/sc*64);
        double hi=maxform(C,u), lo=-maxform(C,neg(u)); if(hi-lo<0.05) continue; // width (u has entries up to 64) of the cell in direction u (total weight 1)
        double m=0,sy=0; for(int i=0;i<k;i++){m+=u[i]*I.y[i];sy+=I.y[i];} m/=sy; if(att%2||m<lo+0.15*(hi-lo)||m>hi-0.15*(hi-lo)) m=(lo+hi)/2; // always a genuine cut
        vector<long long> z(k); for(int i=0;i<k;i++)z[i]=llround(8*(u[i]-m)); if(present(z))continue; if(min(maxform(C,z),maxform(C,neg(z)))<=1e-6)continue; h=z; }
      if(h.empty()){ fprintf(stderr,"no cut found at %s\n",C.path.c_str()); done=false; break; } nspa++; }
    else nval++;
    if(verb>2){ printf("E="); for(int q=0;q<ne;q++)printf("%.6f ",I.e[q]); double tr=0; for(int i=0;i<k;i++)tr+=I.Y[i][i]-I.y[i]*I.y[i]; printf(" trace(cov)=%.3g diag",tr); for(int i=0;i<k;i++)printf(" %.2g",I.Y[i][i]-I.y[i]*I.y[i]); printf("\nCC:"); for(int i=0;i<R;i++)if(C.bas[i].type==7&&C.x[i]>1e-7)printf(" (%d %d %d/%d %d/%d: %.3g)",CC[C.bas[i].a].id[0],CC[C.bas[i].a].id[1],GV[CC[C.bas[i].a].id[2]][0],GV[CC[C.bas[i].a].id[2]][1],GV[CC[C.bas[i].a].id[3]][0],GV[CC[C.bas[i].a].id[3]][1],C.x[i]); printf("\nCCall:"); for(size_t q=0;q<C.cv.size();q++)if(C.cv[q]==1){double v=0;const double*y=&C.Bi[tpos(C)*R];for(int j=0;j<N;j++)v+=y[j]*CC[q].col[j]; printf(" (%d %d %d/%d %d/%d: %.3g)",CC[q].id[0],CC[q].id[1],GV[CC[q].id[2]][0],GV[CC[q].id[2]][1],GV[CC[q].id[3]][0],GV[CC[q].id[3]][1],v);} for(int j=0;j<2;j++)for(int K=0;K<3;K++){int A=pp[3*j+K],B=pq[3*j+K],D=pq[3*j+(K+1)%3];printf(" [%d %d: A%d B%d D%d g=%d h=%d]",j,K,A,B,D,maxratio(C,A,D),maxratio(C,B,D));} printf("\nST:"); for(int i=0;i<R;i++)if((C.bas[i].type==2||C.bas[i].type==5||C.bas[i].type==4||C.bas[i].type==3)&&C.x[i]>1e-7){ printf(" (%d %d %d: %.3g",C.bas[i].type,C.bas[i].a,C.bas[i].b,C.x[i]); if(C.bas[i].type==5)for(int o:OP[C.bas[i].a].o)printf(",%d",o); printf(")");} printf("\n"); }
    if(verb){ printf("w="); for(int i=0;i<k;i++)printf("%.8f ",I.y[i]); printf(" h="); for(auto z:h)printf("%lld ",z); printf("\n"); }
    if(verb) printf("%ld d=%d open=%zu t=%.9f strats=%zu sq=%zu forms=%zu\n",cells,C.depth,st.size(),tcur,C.strats.size(),C.sq.size(),C.G.size());
    if(out){fprintf(out,"S %s ",C.path.empty()?"-":C.path.c_str());for(int i=0;i<k;i++)fprintf(out,"%s%lld",i?",":"",h[i]);fprintf(out,"\n");}
    // keep only squares in basis
    { vector<vector<int>> keep; for(auto&c:C.bas)if(c.type==3)keep.push_back(c.l); C.sq=keep; }
    C.fresh=false; for(auto&x:C.ov)if(x==0)x=-1; C.ccdone=false; Cell D=C; C.depth++;D.depth++; C.path+="0"; D.path+="1"; C.G.push_back(mk(h)); D.G.push_back(mk(neg(h)));
    st.push_back(move(C)); st.push_back(move(D));
  }
  if(out){fprintf(out,"END orders=%zu done=%d cells=%ld leaves=%ld\n",OP.size(),done,cells,leaves);fclose(out);}
  printf("hard=%ld orders=%zu %s k=%d forms0=%zu done=%d cells=%ld leaves=%ld tight=%ld empty=%ld splits(valid=%ld spatial=%ld) maxdepth=%d apex=%ld open=%zu pivots=%lld repairfail=%ld resolves=%ld restarts=%ld time=%.1fs\n",nhard,OP.size(),g.c_str(),k,r.G.size(),done,cells,leaves,tight,empty,nval,nspa,maxd,napex,st.size(),pivots,nrep,nresolve,nfresh,el());
  if(getenv("TIM"))printf("smallLP %.1f/%ld simplex %.1f/%ld orders %.1f/%ld rankS %.1f/%ld tighten %.1f/%ld ratio %.1f/%ld refac %.1f/%ld\n",TT[0],TN[0],TT[1],TN[1],TT[2],TN[2],TT[3],TN[3],TT[4],TN[4],TT[5],TN[5],TT[6],TN[6]);
  return done?0:3;
}
