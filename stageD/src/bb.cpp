// Exact maximum over symmetric sum-free D of min over nontrivial characters of T(chi), by branch and bound, integer arithmetic.
// T(chi) = val(chi)/(n*L), val(chi) = sum_{s in D} (L - 2 k_s), k_s = L*||chi(s)||, L = exponent of the group.
// usage: bb [-u] [-g num/den] [-s secs] m1 m2 ...
//   -u  force the class of (1,0,...,0) into D (valid for Z_p, p prime: every nonempty D has a dilate containing 1)
//   -g  only look for D with min T > num/den (default: exact maximum)
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
static int n,P,X,L; static vector<int> md; static vector<vector<int>> el;
static vector<int> clsof,sz,dbl,bad3; static vector<vector<int>> W; static vector<vector<vector<int>>> sums;
static ll best; static vector<int> bestD; static ll nodes=0; static double tlim; static clock_t t0; static bool timedout=false;
typedef bitset<512> BS;
static vector<int> curD;
void rec(BS D, BS F, vector<ll>& S){
  nodes++;
  if((nodes&1023)==0 && (clock()-t0)/(double)CLOCKS_PER_SEC>tlim){timedout=true;return;}
  BS A; for(int c=0;c<P;c++) if(!D[c]&&!F[c]&&!bad3[c]&&!(dbl[c]>=0&&D[dbl[c]])) A[c]=1;
  // upper bound
  ll ub=LLONG_MAX; int arg=-1; vector<ll> U(X);
  for(int x=0;x<X;x++){ ll u=S[x]; for(int c=A._Find_first();c<P;c=A._Find_next(c)) u+=W[x][c]; U[x]=u; if(u<ub){ub=u;arg=x;} }
  if(A.none()){ if(ub>best){best=ub;bestD=curD;} return; }
  if(ub<=best) return;
  // branch on the available class with the largest weight for the binding character
  int bc=-1,bw=-1; for(int c=A._Find_first();c<P;c=A._Find_next(c)) if(W[arg][c]>bw){bw=W[arg][c];bc=c;}
  // include
  { BS D2=D,F2=F; D2[bc]=1; for(int c=0;c<P;c++) if(D2[c]) for(int z:sums[bc][c]) F2[z]=1;
    bool ok=true; for(int c=0;c<P;c++) if(D2[c]&&F2[c]) ok=false;   // cannot happen if availability is right; safety
    if(ok){ vector<ll> S2=S; for(int x=0;x<X;x++) S2[x]+=W[x][bc]; curD.push_back(bc); rec(D2,F2,S2); curD.pop_back(); if(timedout) return; } }
  // exclude: mark as forbidden (dominated non-maximal leaves are harmless: value <= a maximal superset found elsewhere)
  { BS F2=F; F2[bc]=1; rec(D,F2,S); }
}
int main(int argc,char**argv){
  bool force=false; ll gn=-1,gd=1; tlim=1e18; int i=1;
  for(;i<argc&&argv[i][0]=='-';i++){ string a=argv[i]; if(a=="-u") force=true; else if(a=="-g"){ sscanf(argv[++i],"%lld/%lld",&gn,&gd);} else if(a=="-s") tlim=atof(argv[++i]); }
  for(;i<argc;i++) md.push_back(atoi(argv[i]));
  n=1; L=1; for(int m:md){n*=m; L=L/__gcd(L,m)*m;}
  map<vector<int>,int> id; for(int x=0;x<n;x++){vector<int> e;int y=x;for(int m:md){e.push_back(y%m);y/=m;} id[e]=x; el.push_back(e);}
  auto add=[&](int x,int y,int s){vector<int> e(md.size());for(size_t k=0;k<md.size();k++)e[k]=((el[x][k]+s*el[y][k])%md[k]+md[k])%md[k];return id[e];};
  clsof.assign(n,-1); vector<int> rep; for(int x=1;x<n;x++) if(clsof[x]<0){int y=add(0,x,-1); clsof[x]=clsof[y]=rep.size(); rep.push_back(x); sz.push_back(x==y?1:2);}
  P=rep.size(); if(P>512){fprintf(stderr,"too many classes\n");return 1;}
  dbl.assign(P,-1); bad3.assign(P,0);
  for(int c=0;c<P;c++){int x=rep[c]; int d=add(x,x,1); dbl[c]= d==0?-1:clsof[d]; if(add(d,x,1)==0) bad3[c]=1;}
  sums.assign(P,vector<vector<int>>(P));
  for(int c=0;c<P;c++) for(int c2=0;c2<P;c2++){ set<int> s; int x=rep[c],y=rep[c2]; for(int sg=-1;sg<=1;sg+=2){int z=add(x,y,sg); if(z) s.insert(clsof[z]);} sums[c][c2].assign(s.begin(),s.end()); }
  // characters up to sign, nontrivial
  vector<int> crep; vector<int> seen(n,0); for(int x=1;x<n;x++) if(!seen[x]){ seen[x]=1; seen[add(0,x,-1)]=1; crep.push_back(x);} X=crep.size();
  W.assign(X,vector<int>(P));
  for(int a=0;a<X;a++) for(int c=0;c<P;c++){ ll ph=0; for(size_t k=0;k<md.size();k++) ph+=(ll)(el[crep[a]][k]*el[rep[c]][k]%md[k])*(L/md[k]); ph%=L; ll q=min(ph,L-ph); W[a][c]=(int)((L-2*q)*sz[c]); }
  best = gn<0 ? -1 : (ll)floor((double)gn*n*L/gd+1e-9);   // val > gn/gd * n L  <=>  val > floor(...) when the product is an integer; checked below
  if(gn>=0 && (gn*(ll)n*L)%gd!=0) { best=(gn*(ll)n*L)/gd; }
  ll thr=best;
  t0=clock(); BS D,F; vector<ll> S(X,0);
  if(force){ int c=clsof[id[vector<int>(md.size(),0)]+0]; // placeholder
    vector<int> one(md.size(),0); one[0]=1; c=clsof[id[one]]; D[c]=1; for(int z:sums[c][c]) F[z]=1; for(int x=0;x<X;x++) S[x]+=W[x][c]; curD.push_back(c); }
  rec(D,F,S);
  printf("group"); for(int m:md) printf(" %d",m); printf(" n=%d nodes %lld %s",n,nodes,timedout?"TIMEOUT":"complete");
  if(best>thr){ printf(" best %lld/%lld = %.6f D=",best,(ll)n*L,(double)best/n/L); vector<int> D2=bestD; sort(D2.begin(),D2.end()); for(int c:D2){ printf("("); for(size_t k=0;k<md.size();k++) printf("%s%d",k?",":"",el[rep[c]][k]); printf(")"); } }
  else printf(" nothing above %lld/%lld = %.6f",thr,(ll)n*L,(double)thr/n/L);
  puts(""); return 0;
}
