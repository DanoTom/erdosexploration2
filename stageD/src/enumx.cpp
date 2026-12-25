// all maximal symmetric sum-free D in a finite abelian group; T(chi)=sum_{s in D}(1-|arg chi(s)|/pi)/n ; report max over D of min(d/2, min_chi T)
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u; 
int n;vector<int> md;vector<vector<int>> el;map<vector<int>,int> id;vector<vector<long long>> tc;long long Lc=1;
int P;vector<vector<int>> cls;vector<int> cof;vector<int> sf;vector<vector<pair<int,int>>> tri;// for class i: pairs (j,k) with i+j+k=0 possible
vector<char> st;long cnt=0;long long best[3]={-1,-1,-1};vector<int> bD[3];vector<int> in;vector<int> blk;
void leaf(){ // in = chosen; check maximal
  for(int c=0;c<P;c++) if(!st[c]&&sf[c]){bool ok=true;for(auto&t:tri[c]){bool a=st[t.first]||t.first==c,b=st[t.second]||t.second==c;if(a&&b){ok=false;break;}}if(ok)return;}
  cnt++;int sz=0;for(int c:in)sz+=cls[c].size();long long m=(long long)sz*Lc/2;
  for(auto&t:tc){long long s=0;for(int c:in)s+=t[c];if(s<m)m=s;}
  int k=(3*sz>n)?0:1; if(m>best[k]){best[k]=m;bD[k]=in;}
}
void rec(int c){ if(c==P){leaf();return;}
  if(sf[c]){bool ok=true;for(auto&t:tri[c]){bool a=st[t.first]||t.first==c,b=st[t.second]||t.second==c;if(a&&b){ok=false;break;}}
    if(ok){st[c]=1;in.push_back(c);rec(c+1);in.pop_back();st[c]=0;
      // skipping c only useful if some later/earlier conflict can block it
      bool can=false;for(auto&t:tri[c]){bool a=st[t.first]||t.first>=c,b=st[t.second]||t.second>=c;if(a&&b&&sf[t.first]&&sf[t.second]&&!(t.first==c&&t.second==c)){can=true;break;}} if(!can)return;}}
  rec(c+1);}
int main(int a,char**v){for(int i=1;i<a;i++)md.push_back(atoi(v[i]));n=1;for(int m:md)n*=m;
  for(int x=0;x<n;x++){vector<int> e;int y=x;for(int m:md){e.push_back(y%m);y/=m;}id[e]=x;el.push_back(e);}
  auto add=[&](int x,int y,int s){vector<int> e(md.size());for(size_t i=0;i<md.size();i++)e[i]=((el[x][i]+s*el[y][i])%md[i]+md[i])%md[i];return id[e];};
  cof.assign(n,-1);for(int x=1;x<n;x++)if(cof[x]<0){int y=add(0,x,-1);cof[x]=cof[y]=cls.size();cls.push_back(x==y?vector<int>{x}:vector<int>{x,y});}
  P=cls.size();sf.assign(P,1);tri.resize(P);
  for(int c=0;c<P;c++){set<pair<int,int>> S;for(int x:cls[c])for(int y=1;y<n;y++){int z=add(add(0,x,-1),y,-1);if(z==0)continue;int i=cof[y],j=cof[z];if(i>j)swap(i,j);S.insert({i,j});}
    for(auto p:S){if(p.first==c&&p.second==c)sf[c]=0;}tri[c].assign(S.begin(),S.end());}
  for(int m:md)Lc=Lc/__gcd(Lc,(long long)m)*m;for(int x=1;x<n;x++){vector<long long> t(P,0);for(int c=0;c<P;c++)for(int s:cls[c]){long long ph=0;for(size_t i=0;i<md.size();i++)ph+=(long long)(el[x][i]*el[s][i]%md[i])*(Lc/md[i]);ph%=Lc;long long q=min(ph,Lc-ph);t[c]+=Lc-2*q;}tc.push_back(t);}
  sort(tc.begin(),tc.end());tc.erase(unique(tc.begin(),tc.end()),tc.end());
  st.assign(P,0);rec(0);
  printf("group");for(int m:md)printf(" %d",m);printf(" n=%d maximal %ld |",n,cnt);
  for(int k=0;k<2;k++){printf(" d%s1/3: max-min T %s D=",k?"<=":">",best[k]<0?"none":(to_string(best[k])+"/"+to_string(Lc*(long long)n)+"="+to_string((double)best[k]/Lc/n).substr(0,7)).c_str());for(int c:bD[k]){printf("(");for(size_t i=0;i<md.size();i++)printf("%s%d",i?",":"",el[cls[c][0]][i]);printf(")");}}puts("");}
