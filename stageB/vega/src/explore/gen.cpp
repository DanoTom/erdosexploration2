// generic oracle. n items (<=17), A[n*n]: 0 none,1 full,2+k partial (forward orientation) ; backward entry of a partial pair = 1
#include <vector>
#include <random>
#include <cstring>
#include <algorithm>
#include <cmath>
using namespace std;
extern "C" {
double g_gval(int n,const int*A,const int*ord,int m,const double*w,const double*e,double*M,double*ce){ double g=0;
 for(int i=0;i<m;i++){ int p=ord[i]; g+=w[p]*w[p]/2; if(M)M[p*n+p]+=.5;
  for(int d=1;d<m;d++){ int j=ord[(i+d)%m]; bool stop=false; int part=-1;
   for(int c=0;c<d;c++){ int k=ord[(i+c)%m]; int a=A[k*n+j]; if(a==1){stop=true;break;} if(a>=2){ if(c==0)part=a-2; else {stop=true;break;} } }
   if(stop)break; g+=w[p]*w[j]; if(M)M[p*n+j]+=1; if(part>=0){ g-=e[part]; if(ce)ce[part]-=1; break; } } }
 return g; }
static inline bool adj(int n,const int*A,int i,int j){return A[i*n+j]||A[j*n+i];}
static double freeO(int n,const int*A,const int*ord,int m,const double*w,int*Oset){ unsigned in=0; for(int i=0;i<m;i++)in|=1u<<ord[i]; int f[8],nf=0;
 for(int z=0;z<8;z++)if(!(in>>z&1)){bool ok=1;for(int i=0;i<m;i++)if(adj(n,A,z,ord[i])){ok=0;break;} if(ok)f[nf++]=z;}
 double b=0;int bs=0; for(int S=1;S<(1<<nf);S++){double t=0;bool ok=1;for(int i=0;i<nf&&ok;i++)if(S>>i&1){t+=w[f[i]];for(int j=0;j<i;j++)if((S>>j&1)&&adj(n,A,f[i],f[j]))ok=0;} if(ok&&t>b){b=t;bs=S;}}
 if(Oset){*Oset=0;for(int i=0;i<nf;i++)if(bs>>i&1)*Oset|=1<<f[i];} return b; }
double g_qval(int n,const int*A,const int*ord,int m,const double*w,const double*e,int*Oset){ double s=0;for(int i=0;i<m;i++)s+=w[ord[i]]; double O=freeO(n,A,ord,m,w,Oset); if(O>.5||.5-O>s)return 9; return s*(.3-O)-g_gval(n,A,ord,m,w,e,0,0); }
int g_search(int n,const int*A,const double*w,const double*e,int iters,unsigned seed,int K,int*out,double*vals,const int*base,int nb){ mt19937 r(seed); vector<pair<double,vector<int>>> B; const int ST=n+2;
 for(int it=0;it<iters;it++){ vector<int> v; if(it%2==0&&nb>0){ for(int i=0;i<nb;i++) if(w[base[i]]>1e-9) v.push_back(base[i]); } else { for(int i=8;i<n;i++) if(w[i]>1e-9&&r()%8) v.push_back(i); shuffle(v.begin(),v.end(),r);} 
  for(int i=0;i<8;i++) if(w[i]>1e-9&&r()%4) v.insert(v.begin()+r()%(v.size()+1),i);
  if(v.empty())continue; double cur=g_qval(n,A,v.data(),v.size(),w,e,0); int fail=0;
  while(fail<500){ auto u=v; int t=r()%10; if(t<7&&u.size()>1){int i=r()%u.size();int x=u[i];u.erase(u.begin()+i);u.insert(u.begin()+r()%(u.size()+1),x);} else if(t<8&&u.size()>1){swap(u[r()%u.size()],u[r()%u.size()]);} else { int z=r()%n; if(w[z]<=1e-9){fail++;continue;} auto f=find(u.begin(),u.end(),z); if(f==u.end())u.insert(u.begin()+r()%(u.size()+1),z); else if(u.size()>1)u.erase(f);}
   double q=g_qval(n,A,u.data(),u.size(),w,e,0); if(q<cur-1e-13){cur=q;v=u;fail=0;} else if(q<cur+1e-13){v=u;fail++;} else fail++; }
  auto mi=min_element(v.begin(),v.end()); rotate(v.begin(),mi,v.end()); bool dup=0; for(auto&b:B)if(b.second==v||fabs(b.first-cur)<1e-12)dup=1; if(!dup)B.push_back({cur,v}); }
 sort(B.begin(),B.end()); int N=min<int>(K,B.size()); for(int k=0;k<N;k++){ int*o=out+ST*k; o[0]=B[k].second.size(); for(int i=0;i<o[0];i++)o[2+i]=B[k].second[i]; g_qval(n,A,o+2,o[0],w,e,o+1); vals[k]=B[k].first; } return N; }
int POLY=0; void set_poly(int x){POLY=x;}
int g_blocks(int n,const int*A,const double*w,const double*e,int K,int*out,double*vals){ static thread_local vector<double> W,E; W.resize(1<<n);E.resize(1<<n); double C[17][17]; for(int i=0;i<n;i++)for(int j=0;j<n;j++){int a=A[i*n+j],b=A[j*n+i]; C[i][j]= a>=2?e[a-2]: b>=2?e[b-2]: a?w[i]*w[j]:0;}
 vector<pair<double,int>> B; W[0]=E[0]=0; for(int T=1;T<(1<<n);T++){int v=__builtin_ctz(T),R=T&(T-1);W[T]=W[R]+w[v];double x=E[R];for(int r=R;r;r&=r-1)x+=C[v][__builtin_ctz(r)];E[T]=x;}
 double thr=1e9; for(int T=0;T<(1<<n);T++){double rem=.5-W[T]; if(rem<-1e-12||E[T]>=thr)continue; bool z=0; for(int i=0;i<n;i++)if((T>>i&1)&&w[i]<1e-9){z=1;break;} if(z)continue; for(int p=0;p<n;p++)if(!(T>>p&1)&&w[p]>=rem-1e-12&&w[p]>1e-12){double x=0;for(int r=T;r;r&=r-1){int j=__builtin_ctz(r); x+= POLY&&(A[p*n+j]||A[j*n+p])? w[p]*w[j]:C[p][j];} double c=E[T]+rem/w[p]*x; if(c<thr){B.push_back({c,T*32+p}); if((int)B.size()>40*K){nth_element(B.begin(),B.begin()+K,B.end());B.resize(K);thr=0;for(auto&b:B)thr=max(thr,b.first);}}}}
 int N=min<int>(K,B.size()); partial_sort(B.begin(),B.begin()+N,B.end()); for(int k=0;k<N;k++){out[k]=B[k].second;vals[k]=B[k].first;} return N; }
}
