// Moments of path variables.  A variable is a path of 1..4 non-root vertices labelled by classes (class = function of the adjacency to the roots).
// usage: pmom N modelsfile < spec > out     spec: k adj[k] | cls[2^k] (-1 = impossible) | nvar, then "len l1..l_len" (canonical orientation: labels <= reversed)
// out (text): one line per monomial "id v1 v2 ..." after a header, then triples "id model count" ; probability of the monomial = count/N!
#include <bits/stdc++.h>
using namespace std;
int main(int c,char**v){int N=atoi(v[1]);ifstream f(v[2]);vector<array<int,10>>H;string l;while(getline(f,l)){stringstream s(l);int e;s>>e;array<int,10>a{};for(int i=0;i<N;i++)s>>a[i];H.push_back(a);}
  int k;cin>>k;vector<int>adj(k);for(auto&x:adj)cin>>x;vector<int>cls(1<<k);for(auto&x:cls)cin>>x;int nv;cin>>nv;unordered_map<int,int>var;for(int i=0;i<nv;i++){int L;cin>>L;int key=0;for(int j=0;j<L;j++){int x;cin>>x;key=key*9+x+1;}var[key]=i;}
  int s=N-k;vector<vector<int>>shapes;{vector<int>cur;function<void(int,int)>rec=[&](int r,int mx){if(!r){shapes.push_back(cur);return;}for(int p=min(r,mx);p>=1;p--){cur.push_back(p);rec(r-p,p);cur.pop_back();}};rec(s,4);}
  map<vector<int>,int>mid;vector<array<long long,3>>out;
  for(size_t h=0;h<H.size();h++){auto&g=H[h];map<vector<int>,long long>acc;int p[10];
    function<void(int,int)>roots=[&](int d,int used){if(d<k){for(int i=0;i<N;i++)if(!(used>>i&1)){bool ok=true;for(int j=0;j<d&&ok;j++)if(((g[i]>>p[j])&1)!=((adj[d]>>j)&1))ok=false;if(ok){p[d]=i;roots(d+1,used|1<<i);}}return;}
      int q[10],m=0;for(int i=0;i<N;i++)if(!(used>>i&1))q[m++]=i;int lb[10];for(int i=0;i<m;i++){int pt=0;for(int r=0;r<k;r++)if(g[q[i]]>>p[r]&1)pt|=1<<r;lb[q[i]]=cls[pt];if(cls[pt]<0){fprintf(stderr,"impossible pattern\n");exit(1);}}
      do{for(auto&S:shapes){int o=0;vector<int>mon;bool ok=true;int last=-1,ll=9;for(int L:S){int key=0,rev=0;for(int j=0;j<L&&ok;j++){if(j&&!(g[q[o+j-1]]>>q[o+j]&1))ok=false;key=key*9+lb[q[o+j]]+1;}if(!ok)break;for(int j=L-1;j>=0;j--)rev=rev*9+lb[q[o+j]]+1;
              if(rev<key){ok=false;break;}auto it=var.find(key);if(it==var.end()){ok=false;break;}if(L==ll&&it->second<last){ok=false;break;}last=it->second;ll=L;mon.push_back(it->second);o+=L;}
            if(ok)acc[mon]++;}}while(next_permutation(q,q+m));};
    roots(0,0);for(auto&x:acc){auto it=mid.emplace(x.first,(int)mid.size()).first;out.push_back({it->second,(long long)h,x.second});}}
  printf("%zu %zu\n",mid.size(),out.size());for(auto&x:mid){printf("%d",x.second);for(int q:x.first)printf(" %d",q);printf("\n");}for(auto&t:out)printf("%lld %lld %lld\n",t[0],t[1],t[2]);}
