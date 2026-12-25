// Cyclotomic sum-free sets in Z_p: D = union over c in M of C_c = g^c H, H = index-e subgroup of Z_p^*.
// D sum-free  <=>  for all i,j,k in M: cyclotomic number (j-i, k-i)_e = #{u in C_{j-i}: 1+u in C_{k-i}} = 0.
// D symmetric <=>  M + m = M, m = ((p-1)/2) mod e.  T(a) depends only on the class of a, so min_a T needs e evaluations.
// usage: cyc2 pmin pmax emax dmin   -> per prime: best min T (exact *p^2), its (e,M,|D|), best one-harmonic value S.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
int p,e,m,*lg,*cls,Z[64][64]; long bestT; double bestS; int bTe,bSe; unsigned long bTM,bSM; int bTk,bSk; double dmin;
int isprime(int n){if(n<2)return 0;for(int i=2;i*i<=n;i++)if(n%i==0)return 0;return 1;}
int prim(int p){int f[32],nf=0,n=p-1;for(int q=2;q*q<=n;q++)if(n%q==0){f[nf++]=q;while(n%q==0)n/=q;}if(n>1)f[nf++]=n;
  for(int g=2;g<p;g++){int ok=1;for(int i=0;i<nf;i++){long r=1,b=g,ex=(p-1)/f[i];while(ex){if(ex&1)r=r*b%p;b=b*b%p;ex>>=1;}if(r==1){ok=0;break;}}if(ok)return g;}return -1;}
int M[64],nM; double *cs; 
void evalM(unsigned long mask){
  int k=0; for(int i=0;i<nM;i++) k+=(p-1)/e; if(k<dmin*p) return;
  long mt=-1; double lm=1e18;
  for(int t=0;t<e;t++){ // a = g^t: a*s in class c+t
    long T=0; double L=0;
    for(int x=1;x<p;x++){int c=cls[x]; int src=((c-t)%e+e)%e; if(mask>>src&1){ int y=x<p-x?x:p-x; T+=p-2*y; L+=cos(2*M_PI*x/(double)p);} }
    if(mt<0||T<mt)mt=T; if(L<lm)lm=L;
  }
  double c1=0.4392836029,c0=1-c1,S=c0*k/(double)p+c1*lm/p;
  if(mt>bestT){bestT=mt;bTe=e;bTM=mask;bTk=k;} if(S>bestS){bestS=S;bSe=e;bSM=mask;bSk=k;}
}
void rec(int c,unsigned long mask){ // choose orbits {c, c+m, c+2m,...} under shift by m
  if(c==e){ if(nM) evalM(mask); return; }
  if(mask>>c&1 || (m && 0)) {rec(c+1,mask);return;}
  // orbit of c under +m
  int orb[64],no=0,x=c; do{orb[no++]=x;x=(x+m)%e;}while(x!=c);
  int mn=c; for(int i=0;i<no;i++) if(orb[i]<mn) mn=orb[i];
  if(mn<c){rec(c+1,mask);return;} // orbit already decided
  // option: exclude
  rec(c+1,mask);
  // option: include orbit, check sum-free with current members
  unsigned long nmask=mask; for(int i=0;i<no;i++) nmask|=1UL<<orb[i];
  int saveN=nM; for(int i=0;i<no;i++) M[nM++]=orb[i];
  int ok=1;
  for(int a=0;a<nM&&ok;a++)for(int b=0;b<nM&&ok;b++)for(int cc=0;cc<nM&&ok;cc++){
    int i=M[a],j=M[b],k=M[cc]; if(Z[((j-i)%e+e)%e][((k-i)%e+e)%e]) ok=0; }
  if(ok) rec(c+1,nmask);
  nM=saveN;
}
int main(int argc,char**argv){
  int pmin=atoi(argv[1]),pmax=atoi(argv[2]),emax=atoi(argv[3]); dmin=atof(argv[4]);
  lg=malloc(sizeof(int)*(pmax+1)); cls=malloc(sizeof(int)*(pmax+1));
  for(p=pmin;p<=pmax;p++){ if(!isprime(p)||p<5) continue;
    int g=prim(p); long x=1; for(int i=0;i<p-1;i++){lg[x]=i;x=x*g%p;}
    bestT=-1;bestS=-1;
    for(e=2;e<=emax&&3*e<=p-1;e++){ if((p-1)%e) continue;
      m=((p-1)/2)%e; for(int i=1;i<p;i++) cls[i]=lg[i]%e;
      memset(Z,0,sizeof Z);
      for(int u=1;u<p-1;u++) Z[cls[u]][cls[u+1]]=1;
      nM=0; rec(0,0);
    }
    if(bestT>=0) printf("p=%d minT*p^2=%ld (%.5f) e=%d M=%lx |D|=%d d=%.3f | S=%.6f e=%d M=%lx |D|=%d\n",p,bestT,bestT/(double)p/p,bTe,bTM,bTk,bTk/(double)p,bestS,bSe,bSM,bSk);
    else printf("p=%d none\n",p);
    fflush(stdout);
  }
}
