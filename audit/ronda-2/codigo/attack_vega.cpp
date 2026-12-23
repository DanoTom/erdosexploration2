// Auditor: intenta REFUTAR el Teorema A sin usar ningun certificado (F(W) para una palabra W dada, hasta 20 vertices).
// Uso: attack_vega PALABRA segundos semilla    (por ejemplo 01201201 = Upsilon_3)
// Para el grafo F(W) y pesos enteros w calcula EXACTO  min 4Q(f), f media (o f entera de suma floor(n/2)),
// recorriendo todos los pares (T,p) (el minimo se alcanza ahi por el argumento de "pipage" del Lema 1),
// y hace ascenso local maximizando min 4Q / s^2.  Informa el maximo hallado; > 4/50 seria un contraejemplo.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <random>
#include <chrono>
#include <algorithm>
using namespace std; typedef long long ll;
int n; unsigned adj[20];
static ll W[1<<20], E[1<<20];
// doble=1: suma objetivo s/2 (version con pesos) ; devuelve min 4Q.  doble=0: suma floor(s/2) (version entera), idem
ll minq(const vector<ll>&w, bool half, ll&s){ s=0; for(ll x:w)s+=x; ll tgt2= half? s : 2*(s/2); ll best=1LL<<62;
  W[0]=0;E[0]=0; unsigned N=1u<<n;
  for(unsigned T=1;T<N;T++){ int v=__builtin_ctz(T); unsigned R=T&(T-1); W[T]=W[R]+w[v]; E[T]=E[R]+ w[v]*W[adj[v]&R]; }
  for(unsigned T=0;T<N;T++){ ll r=tgt2-2*W[T]; if(r<0)continue; if(4*E[T]>=best)continue; if(r==0){best=min(best,4*E[T]);continue;}
    for(int p=0;p<n;p++) if(!(T>>p&1) && 2*w[p]>=r){ ll q=4*E[T]+2*r*W[adj[p]&T]; if(q<best)best=q; } }
  return best; }
int main(int c,char**v){ string g=v[1]; double secs=atof(v[2]); unsigned seed=atoi(v[3]); mt19937_64 R(seed);
  n=8+g.size(); auto con=[&](int a,int b){adj[a]|=1u<<b;adj[b]|=1u<<a;}; int N=g.size();
  for(int j=0;j<3;j++)for(int k=0;k<3;k++)if(j!=k)con(j,3+k); for(int j=0;j<3;j++){con(6,j);con(7,3+j);} con(6,7);
  for(int p=0;p<N;p++){int t=g[p]-'0'; con(8+p,t);con(8+p,3+t); for(int q=p+1;q<N;q++)if(g[q]-'0'==(t+1)%3)con(8+p,8+q);}
  for(int u=0;u<n;u++)for(int v=0;v<n;v++)if((adj[u]>>v&1)&&(adj[u]&adj[v])){puts("triangulo");return 1;}
  // C5 inducidos para arrancar cerca de los puntos ajustados
  vector<vector<int>> c5; for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(adj[a]>>b&1)for(int d=0;d<n;d++)if(d!=a&&(adj[b]>>d&1))for(int e=0;e<n;e++)if(e!=b&&e!=a&&(adj[d]>>e&1))for(int f=0;f<n;f++)if((adj[e]>>f&1)&&(adj[f]>>a&1)&&f!=d&&f!=b){ if(a<b&&a<d&&a<e&&a<f&&b<f)c5.push_back({a,b,d,e,f}); }
  auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  double bestall=0, best2=0; vector<ll> bw; ll evals=0, viol=0, ints=0; int starts=0;
  while(el()<secs){ starts++; vector<ll> w(n,0); int mode=R()%4;
    if(mode==0) for(auto&x:w)x=R()%200;
    else if(mode==1){ for(auto&x:w)x=(R()%3)?R()%200:0; }
    else { int m=1+R()%3; for(int t=0;t<m;t++){auto&q=c5[R()%c5.size()]; ll z=20+R()%60; for(int x:q)w[x]+=z;} for(auto&x:w)x+=R()%(mode==2?5:40);} 
    ll s; ll q; { ll t=0; for(ll x:w)t+=x; if(!t)continue; } q=minq(w,true,s); evals++; double cur=(double)q/((double)s*s);
    int fail=0; while(fail<60 && el()<secs){ auto u=w; int a=R()%n,b=R()%n; ll d=1+R()%(1+(R()%2?3:25)); if(R()%3==0){u[a]+=d;} else {d=min(d,u[a]);u[a]-=d;u[b]+=d;} ll s2; { ll t=0; for(ll x:u)t+=x; if(!t)continue; }
      ll q2=minq(u,true,s2); evals++; if((__int128)50*q2>(__int128)4*s2*s2){viol++; printf("CONTRAEJEMPLO %s:",g.c_str()); for(ll x:u)printf(" %lld",x); puts("");}
      double z=(double)q2/((double)s2*s2); if(z>=cur){ if(z>cur+1e-12)fail=0; else fail++; cur=z;w=u;} else fail++; }
    if(cur>bestall){bestall=cur;bw=w;}
    // version entera, n chico de ambas paridades
    for(int r=0;r<5;r++){ vector<ll> u(n,0); int tot=1+R()%60; if(r<2&&!c5.empty()){auto&q=c5[R()%c5.size()]; int z=1+R()%10; for(int x:q)u[x]+=z; tot=R()%6;} for(int i=0;i<tot;i++)u[R()%n]++; ll s3; ll q3=minq(u,false,s3); ints++; if((__int128)50*q3>(__int128)4*s3*s3){viol++; printf("CONTRAEJEMPLO ENTERO %s:",g.c_str()); for(ll x:u)printf(" %lld",x); puts("");} }
  }
  printf("%-22s max beta=%.9f (1/50=0.02) arranques=%d evals=%lld enteros=%lld violaciones=%lld w=",g.c_str(),bestall/4,starts,evals,ints,viol); for(ll x:bw)printf("%lld ",x); puts(""); }
