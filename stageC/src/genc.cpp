// Two-coloured triangle-free flags (1 = red = in the optimal half S, 0 = blue): PSD blocks with symmetry data,
// linear relations, and pattern moments for coloured root types.   usage: genc N outdir k1 k2 ...
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;
struct G{int n;int c[9];int a[9];};int id0[9];
static u64 enc(const G&g,const int*p){u64 k=0;for(int i=0;i<g.n;i++)k=k<<2|g.c[p[i]];for(int i=0;i<g.n;i++)for(int j=0;j<i;j++)k=k<<1|((g.a[p[i]]>>p[j])&1);return k;}
static u64 canon(const G&g,int k=0){int n=g.n;u64 inv[9];for(int i=0;i<n;i++){if(i<k){inv[i]=i;continue;}int d=__builtin_popcount(g.a[i]),s=0,q=0;for(int j=0;j<n;j++)if(g.a[i]>>j&1){int e=__builtin_popcount(g.a[j]);s+=e*e*e;q+=(g.c[j]+1)*(g.c[j]+1)*(e+1);}inv[i]=100+((((u64)g.c[i]*16+d)*8192+s)*8192+q)*512+(g.a[i]&((1<<k)-1));}
  int p[9];iota(p,p+n,0);sort(p+k,p+n,[&](int x,int y){return inv[x]<inv[y];});vector<pair<int,int>>cl;for(int i=k;i<n;){int j=i;while(j<n&&inv[p[j]]==inv[p[i]])j++;if(j-i>1)cl.push_back({i,j});i=j;}for(auto&c:cl)sort(p+c.first,p+c.second);
  u64 best=~0ULL;while(true){best=min(best,enc(g,p));size_t t=0;for(;t<cl.size();t++)if(next_permutation(p+cl[t].first,p+cl[t].second))break;if(t==cl.size())break;}return best;}
static G dec(u64 k,int n){G g;g.n=n;memset(g.a,0,sizeof g.a);for(int i=n-1;i>=0;i--)for(int j=i-1;j>=0;j--){if(k&1){g.a[i]|=1<<j;g.a[j]|=1<<i;}k>>=1;}for(int i=n-1;i>=0;i--){g.c[i]=k&3;k>>=2;}return g;}
static G sub(const G&g,const int*v,int m){G h;h.n=m;for(int i=0;i<m;i++){h.c[i]=g.c[v[i]];h.a[i]=0;for(int j=0;j<m;j++)if(g.a[v[i]]>>v[j]&1)h.a[i]|=1<<j;}return h;}
static vector<G> models(int N){vector<G>cur;{G e;e.n=0;memset(e.a,0,sizeof e.a);cur.push_back(e);}for(int n=1;n<=N;n++){set<u64>s;for(auto&g:cur)for(int m=0;m<(1<<(n-1));m++){bool ok=true;for(int i=0;i<n-1&&ok;i++)if(m>>i&1)if(g.a[i]&m)ok=false;if(!ok)continue;for(int c=0;c<2;c++){G h=g;h.n=n;h.c[n-1]=c;h.a[n-1]=m;for(int i=0;i<n-1;i++)if(m>>i&1)h.a[i]|=1<<(n-1);s.insert(canon(h));}}cur.clear();for(u64 k:s)cur.push_back(dec(k,n));}return cur;}
typedef unordered_map<u64,int> Idx;static int id(Idx&m,u64 k){auto it=m.find(k);if(it!=m.end())return it->second;int v=m.size();m.emplace(k,v);return v;}
int main(int argc,char**argv){iota(id0,id0+9,0);int N=atoi(argv[1]);string dir=argv[2];auto H=models(N);int M=H.size();
  {FILE*o=fopen((dir+"/models.txt").c_str(),"w");for(auto&g:H){int e=0,rr=0;for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(g.a[i]>>j&1){e++;rr+=g.c[i]&&g.c[j];}fprintf(o,"%d %d ",e,rr);for(int i=0;i<N;i++)fprintf(o,"%d",g.c[i]);for(int i=0;i<N;i++)fprintf(o," %d",g.a[i]);fprintf(o,"\n");}fclose(o);}
  {Idx ie,il;FILE*o=fopen((dir+"/eq.txt").c_str(),"w");FILE*l=fopen((dir+"/loc.txt").c_str(),"w");for(int h=0;h<M;h++){const G&g=H[h];map<int,int>me,ml;for(int z=0;z<N;z++){int v[9],m=0;for(int i=0;i<N;i++)if(i!=z)v[m++]=i;G r=sub(g,v,m);me[id(ie,canon(r))]+=g.c[z]?1:-1;
      if(g.c[z])for(int u=0;u<m;u++)if(r.c[u]==1)for(int w=0;w<m;w++)if(r.c[w]==0){int val=((g.a[z]>>v[w])&1)-((g.a[z]>>v[u])&1);if(!val)continue;G q=r;q.c[u]=2;q.c[w]=3;ml[id(il,canon(q))]+=val;}}
    for(auto&x:me)if(x.second)fprintf(o,"%d %d %d\n",x.first,h,x.second);for(auto&x:ml)if(x.second)fprintf(l,"%d %d %d\n",x.first,h,x.second);}fclose(o);fclose(l);}
  FILE*o=fopen((dir+"/psd.txt").c_str(),"w");FILE*b=fopen((dir+"/psd.bin").c_str(),"wb");FILE*sy=fopen((dir+"/sym.txt").c_str(),"w");
  for(int k=N%2;k<N;k+=2){int s=(N-k)/2;auto T=models(k);unordered_map<u64,int>tid;for(size_t i=0;i<T.size();i++)tid[enc(T[i],id0)]=i;vector<Idx>fl(T.size());vector<map<u64,int>>acc(T.size());vector<vector<array<int,4>>>out(T.size());
    for(int h=0;h<M;h++){const G&g=H[h];int p[9];set<int>touched;function<void(int,int)>rec=[&](int d,int used){if(d==k){auto it=tid.find(enc(sub(g,p,k),id0));if(it==tid.end())return;int ti=it->second;touched.insert(ti);int rest[9],m=0;for(int i=0;i<N;i++)if(!(used>>i&1))rest[m++]=i;vector<int>F(1<<m,-1);for(int ms=0;ms<(1<<m);ms++)if(__builtin_popcount(ms)==s){int A[9];memcpy(A,p,sizeof p);int x=k;for(int i=0;i<m;i++)if(ms>>i&1)A[x++]=rest[i];F[ms]=id(fl[ti],canon(sub(g,A,k+s),k));}
          for(int ms=0;ms<(1<<m);ms++)if(F[ms]>=0){int fa=F[ms],fb=F[((1<<m)-1)^ms];if(fa<=fb)acc[ti][(u64)fa<<32|fb]++;}return;}for(int i=0;i<N;i++)if(!(used>>i&1)){p[d]=i;rec(d+1,used|1<<i);}};
      rec(0,0);for(int t:touched){for(auto&x:acc[t])out[t].push_back({(int)(x.first>>32),(int)(x.first&0xffffffff),h,x.second});acc[t].clear();}}
    for(size_t t=0;t<T.size();t++){fprintf(o,"%d %zu %zu\n",k,fl[t].size(),out[t].size());fwrite(out[t].data(),16,out[t].size(),b);
      u64 key=enc(T[t],id0);vector<G>fg(fl[t].size());for(auto&x:fl[t])fg[x.second]=dec(x.first,k+s);int q[9];iota(q,q+k,0);int na=0;string line;
      do{if(enc(T[t],q)!=key)continue;bool inv=true,idn=true;for(int i=0;i<k;i++){if(q[q[i]]!=i)inv=false;if(q[i]!=i)idn=false;}if(!inv||idn)continue;int v[9];for(int i=0;i<k+s;i++)v[i]=i<k?q[i]:i;string l;for(auto&f:fg)l+=" "+to_string(fl[t].at(canon(sub(f,v,k+s),k)));string qs;for(int i=0;i<k;i++)qs+=(i?",":"")+to_string(q[i]);line+=qs+l+"\n";na++;}while(next_permutation(q,q+k));
      fprintf(sy,"%d %zu %d\n%s",k,fl[t].size(),na,line.c_str());}}
  fclose(o);fclose(b);fclose(sy);
  // moments: pattern index = adjacency mask + (colour red ? 1<<k : 0)
  FILE*mo=fopen((dir+"/mom.txt").c_str(),"w");FILE*mb=fopen((dir+"/mom.bin").c_str(),"wb");
  for(int ai=3;ai<argc;ai++){int k=atoi(argv[ai]),s=N-k;auto T=models(k);for(size_t ti=0;ti<T.size();ti++){u64 key=enc(T[ti],id0);vector<vector<int>>aut;{int p[9];iota(p,p+k,0);do{if(enc(T[ti],p)==key)aut.push_back(vector<int>(p,p+k));}while(next_permutation(p,p+k));}
      map<vector<int>,int>mid;vector<array<int,3>>out;for(int h=0;h<M;h++){const G&g=H[h];map<vector<int>,int>acc;int p[9];iota(p,p+N,0);do{if(enc(sub(g,p,k),id0)!=key)continue;int pt[9];for(int i=k;i<N;i++){pt[i]=g.c[p[i]]<<k;for(int r=0;r<k;r++)if(g.a[p[i]]>>p[r]&1)pt[i]|=1<<r;}
          for(int j=0;2*j<=s;j++){if(j&&!(g.a[p[k+2*j-2]]>>p[k+2*j-1]&1))break;vector<int>best;for(auto&au:aut){auto mp=[&](int q){int r=q&(1<<k);for(int i=0;i<k;i++)if(q>>i&1)r|=1<<au[i];return r;};vector<int>v,u;for(int e=0;e<j;e++){int x=mp(pt[k+2*e]),y=mp(pt[k+2*e+1]);if(x>y)swap(x,y);v.push_back(1000+x*32+y);}sort(v.begin(),v.end());for(int i=k+2*j;i<N;i++)u.push_back(mp(pt[i]));sort(u.begin(),u.end());v.insert(v.end(),u.begin(),u.end());if(best.empty()||v<best)best=v;}acc[best]++;}
        }while(next_permutation(p,p+N));for(auto&x:acc){auto it=mid.emplace(x.first,(int)mid.size()).first;out.push_back({it->second,h,x.second});}}
      fprintf(mo,"%d",k);for(int i=0;i<k;i++)fprintf(mo," %d",T[ti].c[i]);for(int i=0;i<k;i++)fprintf(mo," %d",T[ti].a[i]);fprintf(mo," | %zu %zu\n",mid.size(),out.size());vector<vector<int>>names(mid.size());for(auto&x:mid)names[x.second]=x.first;for(auto&v:names){for(size_t i=0;i<v.size();i++)fprintf(mo,i?" %d":"%d",v[i]);fprintf(mo,"\n");}fwrite(out.data(),12,out.size(),mb);}}
  fclose(mo);fclose(mb);fprintf(stderr,"N=%d models %d\n",N,M);}
