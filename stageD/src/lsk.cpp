// lsk = ls2 with the objective min over characters of c0*d + c1*lambda(chi) (Lemma E), weights rounded to 1e-6, no cap at d/2.
// usage as ls2: lsk dmax secs seed p
// local search: maximise min(d/2, min_chi T) over maximal symmetric sum-free D with d<=dmax.  args: dmax secs seed m1 m2 ...
#include <bits/stdc++.h>
using namespace std; int n;vector<int> md;vector<vector<int>> el;map<vector<int>,int> id;
int main(int a,char**v){double dmax=atof(v[1]),secs=atof(v[2]);mt19937_64 rg(atoi(v[3]));for(int i=4;i<a;i++)md.push_back(atoi(v[i]));n=1;for(int m:md)n*=m;
  for(int x=0;x<n;x++){vector<int> e;int y=x;for(int m:md){e.push_back(y%m);y/=m;}id[e]=x;el.push_back(e);}
  vector<vector<int>> A(n,vector<int>(n));vector<int> ng(n);
  for(int x=0;x<n;x++){for(int y=0;y<n;y++){vector<int> e(md.size());for(size_t i=0;i<md.size();i++)e[i]=(el[x][i]+el[y][i])%md[i];A[x][y]=id[e];}}
  for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(A[x][y]==0)ng[x]=y;
  vector<int> cof(n,-1);vector<array<int,2>> cls;for(int x=1;x<n;x++)if(cof[x]<0){int y=ng[x];cof[x]=cof[y]=cls.size();cls.push_back({x,y});}int P=cls.size();
  long long Lc=1;for(int m:md)Lc=Lc/__gcd(Lc,(long long)m)*m;vector<vector<int>> tc;set<vector<int>> seen;for(int x=1;x<n;x++){vector<int> t(P);vector<int> key(P);for(int c=0;c<P;c++){int s=cls[c][0];long long ph=0;for(size_t i=0;i<md.size();i++)ph+=(long long)(el[x][i]*el[s][i]%md[i])*(Lc/md[i]);ph%=Lc;long long q=min(ph,Lc-ph);int sz=cls[c][0]==cls[c][1]?1:2;t[c]=(int)llround(1e6*(0.560716397108+0.439283602892*cos(2*M_PI*(double)q/Lc)))*sz;key[c]=(int)q;}if(seen.insert(key).second)tc.push_back(t);}
  int X=tc.size();vector<vector<int>> tt(P,vector<int>(X));for(int i=0;i<X;i++)for(int c=0;c<P;c++)tt[c][i]=tc[i][c];
  auto wt=[&](int c){return cls[c][0]==cls[c][1]?1:2;};
  double best=0;vector<char> bD;clock_t t0=clock();uniform_real_distribution<double> U(0,1);
  vector<char> D(n,0);vector<int> T(X,0);vector<int> cnt(n,0);int sz=0; // cnt[z]=#{(x,y) in D^2: x+y=z}
  auto flip=[&](int c,int s){for(int e=0;e<wt(c);e++){int x=cls[c][e];if(s>0){for(int y=0;y<n;y++)if(D[y])cnt[A[x][y]]+=2;cnt[A[x][x]]++;D[x]=1;}else{D[x]=0;for(int y=0;y<n;y++)if(D[y])cnt[A[x][y]]-=2;cnt[A[x][x]]--;}}sz+=s*wt(c);for(int i=0;i<X;i++)T[i]+=s*tt[c][i];};
  auto can=[&](int c){int x=cls[c][0];if(D[x]||cnt[x])return false; // x not a sum; also x+x, x-x.., x+d not in D
     if(D[A[x][x]]||A[x][x]==x||A[x][x]==ng[x])return false;for(int y=1;y<n;y++)if(D[y]&&D[A[x][y]])return false;return true;};
  vector<int> pm(P);iota(pm.begin(),pm.end(),0);
  auto fill=[&](){shuffle(pm.begin(),pm.end(),rg);for(int c:pm)if((double)(sz+wt(c))<=dmax*n+1e-9&&can(c))flip(c,1);};
  auto val=[&](){int m=INT_MAX;for(int t:T)m=min(m,t);return (double)m/1e6/n;};
  while((clock()-t0)/(double)CLOCKS_PER_SEC<secs){for(int c=0;c<P;c++)if(D[cls[c][0]])flip(c,-1);fill();double cur=val();int st=0;double temp=.004;
    while(st<4000&&(clock()-t0)/(double)CLOCKS_PER_SEC<secs){vector<char> sv=D;int c=rg()%P;if(D[cls[c][0]]){flip(c,-1);}else{int x=cls[c][0];if(A[x][x]==ng[x]||A[x][x]==x)continue; // insert x, remove conflicts
          for(int k=0;k<P;k++)if(D[cls[k][0]]){int y=cls[k][0];bool bad=A[x][x]==y||A[x][x]==ng[y]||A[y][y]==x||A[y][y]==ng[x]||D[A[x][y]]||D[A[x][ng[y]]];if(bad)flip(k,-1);} if(can(c)&&sz+wt(c)<=dmax*n+1e-9)flip(c,1);}
        fill();double nv=val();st++;temp=.004*exp(-st/900.);if(nv>=cur||U(rg)<exp((nv-cur)/temp)){if(nv>cur+1e-9)st=max(0,st-200);cur=nv;if(cur>best+1e-7){best=cur;bD=D;}}else{for(int k=0;k<P;k++){int x=cls[k][0];if(D[x]&&!sv[x])flip(k,-1);}for(int k=0;k<P;k++){int x=cls[k][0];if(!D[x]&&sv[x])flip(k,1);}}}}
  int s=0;for(char c:bD)s+=c;printf("group");for(int m:md)printf(" %d",m);printf(" n=%d dmax %.3f best %.5f d=%.4f D=",n,dmax,best,(double)s/n);for(int c=0;c<P;c++)if(bD.size()&&bD[cls[c][0]]){for(size_t i=0;i<md.size();i++)printf("%s%d",i?",":"",el[cls[c][0]][i]);printf(" ");}puts("");}
