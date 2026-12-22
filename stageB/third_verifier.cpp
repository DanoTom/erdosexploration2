// third_verifier.cpp -- a third exact verifier (1088-bit integers, own JSON reader, own automorphism search), written from scratch by the
// referee of the second adversarial review, who had only the proof text, the format description and the other programs. Optional.
// build: g++ -O2 -std=c++17 -o third_verifier stageB/third_verifier.cpp      run: xz -dc file.jsonl.xz | ./third_verifier
// independent strict verifier: reads decompressed jsonl on stdin. No code shared with verify_cells.py
#include <bits/stdc++.h>
using namespace std;
typedef long long ll; typedef unsigned long long ull; typedef unsigned __int128 u128;
[[noreturn]] void bad(const string&m){ throw runtime_error(m);}
const int W=17; // 1088 bits two's complement
struct Big{ ull v[W]; Big(){memset(v,0,sizeof v);} 
  bool neg()const{return v[W-1]>>63;}
  bool zero()const{for(int i=0;i<W;i++)if(v[i])return false;return true;}
};
int bitlen(const Big&a){for(int i=W-1;i>=0;i--)if(a.v[i])return 64*i+64-__builtin_clzll(a.v[i]);return 0;}
inline void addmul(Big&r,const Big&a,ll k){ // r += a*k, a>=0
  if(k==0)return; ull m=k<0?(ull)(-k):(ull)k; 
  if(k>0){u128 c=0; for(int i=0;i<W;i++){c+=(u128)a.v[i]*m+r.v[i]; r.v[i]=(ull)c;c>>=64;}}
  else { ull borrow=0; u128 c=0; for(int i=0;i<W;i++){c+=(u128)a.v[i]*m; ull x=(ull)c;c>>=64; ull t=r.v[i]-x; ull b=(r.v[i]<x); ull t2=t-borrow; b+= (t<borrow); r.v[i]=t2;borrow=b;}}
}
// JSON value
struct Val{ int t; Big n; bool ng=false; vector<Val> a; string s; ll small()const{ if(t!=0)bad("not int"); if(bitlen(n)>31)bad("small int too large"); return ng?-(ll)n.v[0]:(ll)n.v[0];} };
struct Ps{ const string&x; size_t i=0; Ps(const string&y):x(y){} void ws(){while(i<x.size()&&(x[i]==' '||x[i]=='\t'||x[i]=='\r'))i++;}
  char pk(){ws(); if(i>=x.size())bad("eof");return x[i];}
  void ex(char c){if(pk()!=c)bad(string("expected ")+c);i++;}
  string str(){ex('"');string r;while(true){if(i>=x.size())bad("eof str");char c=x[i++];if(c=='"')break;if(c=='\\'){ if(i>=x.size())bad("esc"); char d=x[i++]; if(d=='\\'||d=='"'||d=='/')r+=d; else bad("escape not supported");}else {if((unsigned char)c<32||(unsigned char)c>126)bad("nonascii");r+=c;}}return r;}
  Val val(){char c=pk();Val v; if(c=='['){v.t=1;i++; if(pk()==']'){i++;return v;} while(true){v.a.push_back(val());char d=pk();i++;if(d==']')break;if(d!=',')bad("list sep");}return v;}
    if(c=='"'){v.t=2;v.s=str();return v;}
    v.t=0; if(c=='-'){v.ng=true;i++;} if(i>=x.size()||!isdigit(x[i]))bad("not an integer"); size_t st=i; while(i<x.size()&&isdigit(x[i])){ // n=n*10+d
        u128 cc=x[i]-'0'; for(int j=0;j<W;j++){cc+=(u128)v.n.v[j]*10;v.n.v[j]=(ull)cc;cc>>=64;} if(cc||bitlen(v.n)>900)bad("integer too large for this verifier"); i++;}
    if(x[st]=='0'&&i-st>1)bad("leading zero"); if(i<x.size()&&(x[i]=='.'||x[i]=='e'||x[i]=='E'))bad("float"); return v;}
  map<string,Val> obj(){map<string,Val> m; ex('{'); while(true){string k=str();ex(':');Val v=val(); if(!m.emplace(k,v).second)bad("duplicate key "+k); char d=pk();i++; if(d=='}')break; if(d!=',')bad("obj sep");} ws(); if(i!=x.size())bad("trailing data"); return m;}
};
int n; bool A[32][32]; vector<vector<ll>> root;
// exists automorphism with pinned images?
bool ext(vector<int>&img,vector<int>&used,int v){ while(v<n&&img[v]>=0)v++; if(v==n){ for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(A[i][j]!=A[img[i]][img[j]])return false; return true;}
  for(int c=0;c<n;c++)if(!used[c]){bool ok=true;for(int u=0;u<n&&ok;u++)if(img[u]>=0&&A[u][v]!=A[img[u]][c])ok=false; if(!ok)continue; img[v]=c;used[c]=1;if(ext(img,used,v+1))return true;img[v]=-1;used[c]=0;} return false;}
bool existsAut(const vector<int>&fix,int a,int b){vector<int> img(n,-1),used(n,0);for(int f:fix){img[f]=f;used[f]=1;} if(img[a]>=0)return a==b; if(used[b])return false; img[a]=b;used[b]=1; 
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(img[i]>=0&&img[j]>=0&&A[i][j]!=A[img[i]][img[j]])return false; return ext(img,used,0);}
struct Rec{bool split; vector<ll> h; string raw;};
unordered_map<string,Rec> node; ll leaves=0,visited=0,maxdepth=0,strat=0,prods=0; 
double minslack=1e9;
const Val& list_(const Val&v){if(v.t!=1)bad("not a list");return v;}
void nonneg(const Val&v){if(v.t!=0||(v.ng&&!v.n.zero()))bad("not a nonneg integer");}
void validity(const Val&c,const vector<ll>&target,const vector<vector<ll>>&G){ list_(c); if(c.a.empty())bad("empty multiplier list"); nonneg(c.a[0]); if(c.a[0].n.zero())bad("zero denominator");
  vector<Big> r(n); for(int i=0;i<n;i++)addmul(r[i],c.a[0].n,target[i]);
  for(size_t q=1;q<c.a.size();q++){const Val&t=list_(c.a[q]); if(t.a.size()!=2)bad("mult shape"); ll a=t.a[0].small(); nonneg(t.a[1]); if(a<0||a>=(ll)G.size())bad("mult index"); for(int i=0;i<n;i++)addmul(r[i],t.a[1].n,-G[a][i]);}
  for(int i=0;i<n;i++)if(r[i].neg())bad("half validity not proved");}
int K=50;
void leaf(const map<string,Val>&m,const vector<vector<ll>>&G){
  const Val&D=m.at("D"); nonneg(D); if(D.n.zero())bad("D=0");
  vector<vector<Big>> R(n,vector<Big>(n)); // R[i][j], i<=j : K*(D*(avg cost)+..) - D*(coeff of s^2) ; must be <=0 ; stored negated
  for(int i=0;i<n;i++)for(int j=i;j<n;j++)addmul(R[i][j],D.n,i==j?1:2);
  Big tot; 
  for(const Val&it:list_(m.at("s")).a){ list_(it); if(it.a.size()<3)bad("strategy shape"); ll T=it.a[0].small(); nonneg(it.a[2]); const Big&w=it.a[2].n; addmul(tot,w,4); strat++;
    ll cf[32][32]; memset(cf,0,sizeof cf); // 2Q for T,p ; 4Q for w/2 -> handle factor
    if(T==-1){ for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(A[i][j])addmul(R[i][j],w,-(ll)K); // (4w/D)*Q(w/2)=(w/D)*sum ww
      continue;}
    if(it.a.size()!=5)bad("strategy shape5"); ll p=it.a[1].small(); if(T<0||T>=(1LL<<n)||p<0||p>=n||(T>>p&1))bad("bad T,p");
    vector<ll> t1(n),t2(n); for(int i=0;i<n;i++){bool in=T>>i&1; t1[i]=in?-1:1; t2[i]=(in||i==p)?1:-1;}
    validity(it.a[3],t1,G); validity(it.a[4],t2,G);
    // 2Q = 2*sum_{uv in E(T)} w_u w_v + (s-2w(T)) * w(N(p)&T)
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(A[i][j]&&(T>>i&1)&&(T>>j&1))cf[i][j]+=2;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if((T>>j&1)&&A[p][j]){ int a=min(i,j),b=max(i,j); cf[a][b]+=t1[i]; }
    for(int i=0;i<n;i++)for(int j=i;j<n;j++)if(cf[i][j])addmul(R[i][j],w,-2*(ll)K*cf[i][j]); // (4w)*Q = 2w*(2Q)
  }
  { Big z=tot; addmul(z,D.n,-1); if(!z.zero())bad("weights do not sum to 1"); }
  for(const Val&c:list_(m.at("c")).a){list_(c); if(c.a.size()!=3)bad("prod shape"); ll a=c.a[0].small(),b=c.a[1].small(); nonneg(c.a[2]); if(a<0||b<0||a>=(ll)G.size()||b>=(ll)G.size())bad("prod index"); prods++;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){ ll k=i==j?G[a][i]*G[b][i]:G[a][i]*G[b][j]+G[a][j]*G[b][i]; if(k)addmul(R[i][j],c.a[2].n,-(ll)K*k);} }
  for(const Val&q:list_(m.at("q")).a){list_(q); if((int)q.a.size()!=n+1)bad("square shape"); nonneg(q.a[0]); vector<ll> l(n);for(int i=0;i<n;i++)l[i]=q.a[i+1].small(); prods++;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){ ll k=i==j?l[i]*l[i]:2*l[i]*l[j]; if(abs(k)>(1LL<<53))bad("square coefficient too large here"); if(k)addmul(R[i][j],q.a[0].n,-(ll)K*k);} }
  for(int i=0;i<n;i++)for(int j=i;j<n;j++)if(R[i][j].neg())bad("negative coefficient");
}
void walk(const string&p,vector<vector<ll>>&G){ auto it=node.find(p); if(it==node.end())bad("missing cell "+p); visited++; maxdepth=max(maxdepth,(ll)p.size());
  Rec&r=it->second; if(r.split){ G.push_back(r.h); walk(p+"0",G); for(ll&x:G.back())x=-x; walk(p+"1",G); G.pop_back(); }
  else { try{auto m=Ps(r.raw).obj(); leaf(m,G);}catch(exception&e){bad("leaf '"+p+"': "+e.what());} leaves++; } }
int main(int argc,char**argv){ if(argc>1)K=atoi(argv[1]); try{ ios::sync_with_stdio(false); string line; if(!getline(cin,line))bad("empty"); auto h=Ps(line).obj(); if(h.size()!=2||!h.count("core")||!h.count("root")||h["core"].t!=2)bad("header");
  string g=h["core"].s; if(g.empty())bad("g6"); n=g[0]-63; if(n<1||n>30)bad("order"); { vector<int> b; for(size_t i=1;i<g.size();i++){int c=g[i]-63;if(c<0||c>63)bad("g6 char");for(int k=5;k>=0;k--)b.push_back(c>>k&1);} size_t t=0; for(int j=1;j<n;j++)for(int i=0;i<j;i++){if(t>=b.size())bad("g6 short");A[i][j]=A[j][i]=b[t++];} if(b.size()-t>=6)bad("g6 long");for(;t<b.size();t++)if(b[t])bad("g6 pad"); }
  int ed=0; for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(A[i][j]){ed++;for(int k=0;k<n;k++)if(A[i][k]&&A[j][k])bad("triangle");}
  for(const Val&f:list_(h["root"]).a){vector<ll> v;for(const Val&x:list_(f).a)v.push_back(x.small()); if((int)v.size()!=n)bad("root len"); root.push_back(v);}
  if((int)root.size()<n)bad("few roots"); int ni=0; vector<pair<int,int>> sy;
  for(size_t r=0;r<root.size();r++){auto&v=root[r]; if((int)r<n){for(int i=0;i<n;i++)if(v[i]!=(i==(int)r))bad("coord");continue;}
     bool ind=true;for(ll x:v)if(x!=2&&x!=-3)ind=false; if(ind){ for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(v[i]==-3&&v[j]==-3&&A[i][j])bad("dependent set");ni++;continue;}
     int a=-1,b=-1;for(int i=0;i<n;i++){if(v[i]==1){if(a>=0)bad("form");a=i;}else if(v[i]==-1){if(b>=0)bad("form");b=i;}else if(v[i])bad("form");} if(a<0||b<0)bad("form"); sy.push_back({a,b});}
  vector<int> reps; for(auto&q:sy)if(find(reps.begin(),reps.end(),q.first)==reps.end())reps.push_back(q.first);
  for(auto&q:sy){vector<int> fix; for(int a:reps){if(a==q.first)break;fix.push_back(a);} if(!existsAut(fix,q.first,q.second))bad("symmetry form");}
  while(getline(cin,line)){auto m=Ps(line).obj(); if(!m.count("p")||m["p"].t!=2)bad("path"); string p=m["p"].s; for(char c:p)if(c!='0'&&c!='1')bad("path char"); Rec r; if(m.count("h")){if(m.size()!=2)bad("split keys");r.split=true;for(const Val&x:list_(m["h"]).a)r.h.push_back(x.small()); if((int)r.h.size()!=n)bad("split len");}
     else {if(m.size()!=5||!m.count("D")||!m.count("s")||!m.count("c")||!m.count("q"))bad("leaf keys");r.split=false; r.raw=line;} if(!node.emplace(p,move(r)).second)bad("dup path");}
  auto G=root; walk("",G); if(visited!=(ll)node.size())bad("unreachable"); printf("ACCEPT %s k=%d e=%d indforms=%d symforms=%zu leaves=%lld nodes=%lld depth=%lld strategies=%lld products+squares=%lld\n",g.c_str(),n,ed,ni,sy.size(),leaves,visited,maxdepth,strat,prods);
 }catch(exception&e){printf("REJECT %s\n",e.what());return 1;} }
