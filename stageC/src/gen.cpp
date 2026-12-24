// Two-coloured triangle-free flag data.  colour 1 = red = vertex of the optimal half S, 0 = blue.
// usage: gen N outdir
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef long long ll;
struct G{int n; int c[9]; int a[9];};
static u64 enc(const G&g,const int*p){ u64 k=0; for(int i=0;i<g.n;i++)k=k<<3|g.c[p[i]];
  for(int i=0;i<g.n;i++)for(int j=0;j<i;j++)k=k<<1|((g.a[p[i]]>>p[j])&1); return k;}
// canonical key; the first k vertices keep their place
static u64 canon(const G&g,int k=0){
  int n=g.n; u64 inv[9]; for(int i=0;i<n;i++){ if(i<k){inv[i]=i;continue;}
    int d=__builtin_popcount(g.a[i]); int s=0,q=0; for(int j=0;j<n;j++)if(g.a[i]>>j&1){int e=__builtin_popcount(g.a[j]);s+=e*e*e; q+=(g.c[j]+1)*(g.c[j]+1);}
    inv[i]=100+((((u64)g.c[i]*16+d)*4096+s)*512+q)*512+(g.a[i]&((1<<k)-1)); }
  int p[9]; iota(p,p+n,0); sort(p+k,p+n,[&](int x,int y){return inv[x]<inv[y];});
  // permute inside classes
  vector<pair<int,int>> cl; for(int i=k;i<n;){int j=i; while(j<n&&inv[p[j]]==inv[p[i]])j++; if(j-i>1)cl.push_back({i,j}); i=j;}
  for(auto&c:cl)sort(p+c.first,p+c.second);
  u64 best=~0ULL; 
  while(true){ best=min(best,enc(g,p)); size_t t=0; for(;t<cl.size();t++){ if(next_permutation(p+cl[t].first,p+cl[t].second))break; } if(t==cl.size())break; }
  return best;
}
static G dec(u64 k,int n){G g; g.n=n; memset(g.a,0,sizeof g.a); for(int i=n-1;i>=0;i--)for(int j=i-1;j>=0;j--){ if(k&1){g.a[i]|=1<<j;g.a[j]|=1<<i;} k>>=1;} for(int i=n-1;i>=0;i--){g.c[i]=k&7;k>>=3;} return g;}
static G sub(const G&g,const int*v,int m){G h;h.n=m;for(int i=0;i<m;i++){h.c[i]=g.c[v[i]];h.a[i]=0;for(int j=0;j<m;j++)if(g.a[v[i]]>>v[j]&1)h.a[i]|=1<<j;}return h;}
static vector<G> models(int N){ vector<G> cur; {G e; e.n=0; memset(e.a,0,sizeof e.a); cur.push_back(e);} 
  for(int n=1;n<=N;n++){ set<u64> s; for(auto&g:cur)for(int m=0;m<(1<<(n-1));m++){ bool ok=true; for(int i=0;i<n-1&&ok;i++)if(m>>i&1)if(g.a[i]&m)ok=false; if(!ok)continue;
      for(int c=0;c<2;c++){G h=g;h.n=n;h.c[n-1]=c;h.a[n-1]=m;for(int i=0;i<n-1;i++)if(m>>i&1)h.a[i]|=1<<(n-1); s.insert(canon(h));}}
    cur.clear(); for(u64 k:s)cur.push_back(dec(k,n)); }
  return cur;}
typedef unordered_map<u64,int> Idx;
static int id(Idx&m,u64 k){auto it=m.find(k); if(it!=m.end())return it->second; int v=m.size(); m.emplace(k,v); return v;}
struct Trip{int r,h,v;};
static void dump(const string&f,const vector<Trip>&t){FILE*o=fopen(f.c_str(),"wb");fwrite(t.data(),sizeof(Trip),t.size(),o);fclose(o);}
static void addmap(vector<Trip>&t,map<int,int>&m,int h){for(auto&x:m)if(x.second)t.push_back({x.first,h,x.second});m.clear();}
int main(int argc,char**argv){
  int N=atoi(argv[1]); string dir=argv[2]; int strat=argc>3?atoi(argv[3]):1; auto H=models(N); int M=H.size(); fprintf(stderr,"models %d\n",M);
  {FILE*o=fopen((dir+"/models.txt").c_str(),"w"); for(auto&g:H){int rr=0;for(int i=0;i<N;i++)for(int j=0;j<i;j++)if((g.a[i]>>j&1)&&g.c[i]&&g.c[j])rr++; fprintf(o,"%d ",rr); for(int i=0;i<N;i++)fprintf(o,"%d",g.c[i]); for(int i=0;i<N;i++)fprintf(o," %d",g.a[i]); fprintf(o,"\n");}fclose(o);}
  // equalities, local optimality, independent sets
  { Idx ie,il,is; vector<Trip> te,tl,ts; map<int,int> me,ml,ms;
    for(int h=0;h<M;h++){ const G&g=H[h]; for(int z=0;z<N;z++){ int v[9],m=0; for(int i=0;i<N;i++)if(i!=z)v[m++]=i; G r=sub(g,v,m);
        me[id(ie,canon(r))]+= g.c[z]?1:-1;
        if(g.c[z]) for(int u=0;u<m;u++)if(r.c[u]==1)for(int w=0;w<m;w++)if(r.c[w]==0){ int val=((g.a[z]>>v[w])&1)-((g.a[z]>>v[u])&1); if(!val)continue; G q=r; q.c[u]=2;q.c[w]=3; ml[id(il,canon(q))]+=val; }
        for(int w=0;w<m;w++){G q=r; q.c[w]+=2; ms[id(is,canon(q))]+=2-5*((g.a[z]>>v[w])&1);}
        for(int a=0;a<m;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++){ G q=r; q.c[a]+=4;q.c[b]+=4;q.c[c]+=4; int s=((g.a[z]>>v[a])&1)+((g.a[z]>>v[b])&1)+((g.a[z]>>v[c])&1); ms[id(is,canon(q))]+=2-5*(s>=2);}
      }
      addmap(te,me,h);addmap(tl,ml,h);addmap(ts,ms,h);}
    dump(dir+"/eq.bin",te);dump(dir+"/loc.bin",tl);dump(dir+"/ind.bin",ts); fprintf(stderr,"eq %zu loc %zu ind %zu\n",ie.size(),il.size(),is.size()); }
  // PSD blocks
  { FILE*o=fopen((dir+"/psd.txt").c_str(),"w"); FILE*b=fopen((dir+"/psd.bin").c_str(),"wb");
    for(int k=N%2;k<N;k+=2){ int s=(N-k)/2; auto T=models(k); unordered_map<u64,int> tid; int id0[9];iota(id0,id0+9,0); for(size_t i=0;i<T.size();i++)tid[enc(T[i],id0)]=i;
      vector<Idx> fl(T.size()); vector<unordered_map<u64,int>> acc(T.size()); vector<vector<array<int,4>>> out(T.size());
      for(int h=0;h<M;h++){ const G&g=H[h]; int p[9]; 
        function<void(int,int)> rec=[&](int d,int used){ if(d==k){ G t=sub(g,p,k); auto it=tid.find(enc(t,id0)); if(it==tid.end())return; int ti=it->second; int rest[9],m=0; for(int i=0;i<N;i++)if(!(used>>i&1))rest[m++]=i;
              for(int ms=0;ms<(1<<m);ms++)if(__builtin_popcount(ms)==s){ int A[9],B[9]; memcpy(A,p,sizeof p);memcpy(B,p,sizeof p); int x=k,y=k; for(int i=0;i<m;i++)if(ms>>i&1)A[x++]=rest[i];else B[y++]=rest[i];
                int fa=id(fl[ti],canon(sub(g,A,k+s),k)),fb=id(fl[ti],canon(sub(g,B,k+s),k)); if(fa<=fb)acc[ti][(u64)fa<<32|fb]++; } return; }
          for(int i=0;i<N;i++)if(!(used>>i&1)){p[d]=i;rec(d+1,used|1<<i);} };
        rec(0,0); for(size_t t=0;t<T.size();t++){for(auto&x:acc[t])out[t].push_back({(int)(x.first>>32),(int)(x.first&0xffffffff),h,x.second});acc[t].clear();} }
      for(size_t t=0;t<T.size();t++){ fprintf(o,"%d %zu %zu\n",k,fl[t].size(),out[t].size()); fwrite(out[t].data(),16,out[t].size(),b);} }
    fclose(o);fclose(b); }
  // strategy tensors: k=N-4 roots, extras x,y,z1,z2
  if(strat){ int k=N-4; auto T=models(k); unordered_map<u64,int> tid; int id0[9];iota(id0,id0+9,0); for(size_t i=0;i<T.size();i++)tid[enc(T[i],id0)]=i;
    FILE*o=fopen((dir+"/strat.txt").c_str(),"w"); FILE*b=fopen((dir+"/strat.bin").c_str(),"wb"); int P=1<<k;
    // pair index = redpattern*P+bluepattern ; quad entry index (a+1)*(P*P+1)+(b+1), a or b = -1 if absent.  value: coefficient
    vector<vector<array<int,4>>> out(T.size());
    for(int h=0;h<M;h++){ const G&g=H[h]; vector<unordered_map<int,int>> acc(T.size()); int p[9]; iota(p,p+N,0);
      do{ G t=sub(g,p,k); auto it=tid.find(enc(t,id0)); if(it==tid.end())continue; int x=p[k],y=p[k+1],z1=p[k+2],z2=p[k+3]; if(!(g.a[x]>>y&1))continue; 
        auto pat=[&](int v){int q=0;for(int i=0;i<k;i++)if(g.a[v]>>p[i]&1)q|=1<<i;return q;};
        auto sg=[&](int v,int z,int&a)->int{ if(g.c[v]==g.c[z])return 0; if(g.c[v]){a=pat(v)*P+pat(z);return -1;} a=pat(z)*P+pat(v);return 1;};
        int a=-1,c=-1; int s1=sg(x,z1,a); if(!s1)continue; if(g.c[y]) acc[it->second][(a+1)*(P*P+1)]+=2*s1; int s2=sg(y,z2,c); if(s2) acc[it->second][(a+1)*(P*P+1)+c+1]+=s1*s2;
      }while(next_permutation(p,p+N));
      for(size_t t=0;t<T.size();t++)for(auto&x:acc[t])if(x.second){int A=x.first/(P*P+1)-1,B=x.first%(P*P+1)-1;out[t].push_back({A,B,h,x.second});} }
    for(size_t t=0;t<T.size();t++){fprintf(o,"%d %d %zu\n",k,P,out[t].size());fwrite(out[t].data(),16,out[t].size(),b);} fclose(o);fclose(b); }
}
