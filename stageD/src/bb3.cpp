// bb3 = bb2 plus two options for Z_p:
//   -w  window bound: |xD ∩ [-w,w]| <= 2*ceil(w/2) for w < p/4, since xD ∩ [1,w] is a sum-free set of integers
//   -c  only search D whose best character is 1 (slower in practice; not used for the results)
// The certificates for 137 <= p <= 151 were produced with: bb3 -u -w -g 2/25 -s 300 p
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
static vector<int> curD; static int Rmax; static int curE=0; static vector<int> elw; static bool canon=false, winb=false; static int canonIdx=-1; static vector<vector<int>> lev; // lev[x][c] = |x*rep[c]| in Z_p

void rec(BS D, BS F, vector<ll>& S){
  nodes++;
  if((nodes&1023)==0 && (clock()-t0)/(double)CLOCKS_PER_SEC>tlim){timedout=true;return;}
  BS A; for(int c=0;c<P;c++) if(!D[c]&&!F[c]&&!bad3[c]&&!(dbl[c]>=0&&D[dbl[c]])) A[c]=1;
  // upper bound
  ll ub=LLONG_MAX; int arg=-1; vector<ll> U(X);
  vector<int> av; for(int c=A._Find_first();c<P;c=A._Find_next(c)) av.push_back(c);
  int R=Rmax-curE; // remaining element budget
  if(av.empty()){ for(int x=0;x<X;x++) if(S[x]<ub){ub=S[x];arg=x;} if(ub>best){best=ub;bestD=curD;} return; }
  static vector<pair<int,int>> it; // (per-element weight, size)
  auto knap=[&](vector<double>& wpe)->double{ // fractional knapsack: per-element weights wpe over av, sizes sz
      it.clear(); for(size_t i=0;i<av.size();i++) it.push_back({(int)i,sz[av[i]]});
      sort(it.begin(),it.end(),[&](const pair<int,int>&a,const pair<int,int>&b){return wpe[a.first]>wpe[b.first];});
      double tot=0; int rem=R; for(auto&q:it){ if(rem<=0) break; int t=min(rem,q.second); tot+=t*wpe[q.first]; rem-=t; } return tot; };
  vector<double> wpe(av.size());
  static vector<int> slack, sufm; static vector<pair<int,int>> lv;
  for(int x=0;x<X;x++){
    double u;
    if(!winb){ for(size_t i=0;i<av.size();i++) wpe[i]=W[x][av[i]]/(double)sz[av[i]]; u=S[x]+knap(wpe); }
    else {
      int Q=(n-1)/4; // windows w = 1..Q-? with 2w < n/2, i.e. w < n/4
      slack.assign(Q+2,0); sufm.assign(Q+2,INT_MAX);
      for(int w=1;w<=Q;w++) slack[w]=2*((w+1)/2);
      for(int c:curD){ int j=lev[x][c]; for(int w=max(j,1);w<=Q;w++) slack[w]-=2; }
      for(int w=Q;w>=1;w--) sufm[w]=min(slack[w],sufm[w+1]);
      lv.clear(); for(int c:av) lv.push_back({lev[x][c],c}); sort(lv.begin(),lv.end());
      u=S[x]; int rem=R, ch=0;
      for(auto&q:lv){ if(rem<=0) break; int j=q.first; if(j<=Q && ch+2>sufm[j]) continue; u+=W[x][q.second]; rem-=2; ch+=2; }
    }
    ll uu=(ll)floor(u+1e-6); U[x]=uu; if(uu<ub){ub=uu;arg=x;} }
  if(canon){ for(int x=0;x<X;x++) if(S[canonIdx]>U[x]) return; }
  if(ub<=best) return;
  { // Lagrangian mixtures of the three tightest characters
    vector<int> ord(X); iota(ord.begin(),ord.end(),0); partial_sort(ord.begin(),ord.begin()+min(3,X),ord.end(),[&](int a,int b){return U[a]<U[b];});
    int K=min(3,X); for(int m=1;m<(1<<K);m++){ if(__builtin_popcount(m)<2) continue; double pi=1.0/__builtin_popcount(m); double base=0;
      for(size_t i=0;i<av.size();i++){ double w=0; for(int k=0;k<K;k++) if(m>>k&1) w+=pi*W[ord[k]][av[i]]; wpe[i]=w/sz[av[i]]; }
      for(int k=0;k<K;k++) if(m>>k&1) base+=pi*S[ord[k]];
      ll uu=(ll)floor(base+knap(wpe)+1e-6); if(uu<=best) return; } }
  // branch on the available class with the largest weight for the binding character
  int bc=-1,bw=-1; for(int c=A._Find_first();c<P;c=A._Find_next(c)) if(W[arg][c]>bw){bw=W[arg][c];bc=c;}
  // include
  { BS D2=D,F2=F; D2[bc]=1; for(int c=0;c<P;c++) if(D2[c]) for(int z:sums[bc][c]) F2[z]=1;
    bool ok=true; for(int c=0;c<P;c++) if(D2[c]&&F2[c]) ok=false;   // cannot happen if availability is right; safety
    if(ok){ vector<ll> S2=S; for(int x=0;x<X;x++) S2[x]+=W[x][bc]; curD.push_back(bc); curE+=sz[bc]; rec(D2,F2,S2); curE-=sz[bc]; curD.pop_back(); if(timedout) return; } }
  // exclude: mark as forbidden (dominated non-maximal leaves are harmless: value <= a maximal superset found elsewhere)
  { BS F2=F; F2[bc]=1; rec(D,F2,S); }
}
int main(int argc,char**argv){
  bool force=false; ll gn=-1,gd=1; tlim=1e18; int i=1;
  for(;i<argc&&argv[i][0]=='-';i++){ string a=argv[i]; if(a=="-u") force=true; else if(a=="-c") canon=true; else if(a=="-w") winb=true; else if(a=="-g"){ sscanf(argv[++i],"%lld/%lld",&gn,&gd);} else if(a=="-s") tlim=atof(argv[++i]); }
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
  W.assign(X,vector<int>(P)); lev.assign(X,vector<int>(P,0));
  for(int a=0;a<X;a++){ if(md.size()==1&&crep[a]==1) canonIdx=a; for(int c=0;c<P;c++){ if(md.size()==1){ int y=(int)((ll)crep[a]*rep[c]%n); lev[a][c]=min(y,n-y);} } }
  if(winb&&md.size()!=1){fprintf(stderr,"-w needs a cyclic group of prime order\n");return 1;}
  if(canon&&(md.size()!=1||canonIdx<0)){fprintf(stderr,"-c needs Z_p\n");return 1;}
  for(int a=0;a<X;a++) for(int c=0;c<P;c++){ ll ph=0; for(size_t k=0;k<md.size();k++) ph+=(ll)(el[crep[a]][k]*el[rep[c]][k]%md[k])*(L/md[k]); ph%=L; ll q=min(ph,L-ph); W[a][c]=(int)((L-2*q)*sz[c]); }
  best = gn<0 ? -1 : (ll)floor((double)gn*n*L/gd+1e-9);   // val > gn/gd * n L  <=>  val > floor(...) when the product is an integer; checked below
  if(gn>=0 && (gn*(ll)n*L)%gd!=0) { best=(gn*(ll)n*L)/gd; }
  ll thr=best;
  { auto isprime=[](int q){ if(q<2) return false; for(int d=2;d*d<=q;d++) if(q%d==0) return false; return true; };
    int p2=0; for(int q=2;q<=n;q++) if(n%q==0&&isprime(q)&&q%3==2){p2=q;break;}
    if(p2) Rmax=(int)floor(n*(1.0/3+1.0/(3*p2))+1e-9); else if(n%3==0) Rmax=n/3; else Rmax=(int)floor(n*(1.0/3-1.0/(3*L))+1e-9); }
  t0=clock(); BS D,F; vector<ll> S(X,0);
  if(force){ int c=clsof[id[vector<int>(md.size(),0)]+0]; // placeholder
    vector<int> one(md.size(),0); one[0]=1; c=clsof[id[one]]; D[c]=1; for(int z:sums[c][c]) F[z]=1; for(int x=0;x<X;x++) S[x]+=W[x][c]; curD.push_back(c); curE+=sz[c]; }
  rec(D,F,S);
  printf("group"); for(int m:md) printf(" %d",m); printf(" n=%d nodes %lld %s",n,nodes,timedout?"TIMEOUT":"complete");
  if(best>thr){ printf(" best %lld/%lld = %.6f D=",best,(ll)n*L,(double)best/n/L); vector<int> D2=bestD; sort(D2.begin(),D2.end()); for(int c:D2){ printf("("); for(size_t k=0;k<md.size();k++) printf("%s%d",k?",":"",el[rep[c]][k]); printf(")"); } }
  else printf(" nothing above %lld/%lld = %.6f",thr,(ll)n*L,(double)thr/n/L);
  puts(""); return 0;
}
