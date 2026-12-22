/* Auditor: lee graph6 (n<=13) por stdin y deja pasar los grafos sin triangulos maximales (mtf);
   imprime "graph6 1" si ademas no tiene gemelos (nucleo), "graph6 0" si los tiene. */
#include <stdio.h>
#include <string.h>
int main(void){ char s[128]; 
 while(fgets(s,sizeof s,stdin)){ int L=strcspn(s,"\r\n"); s[L]=0; int n=s[0]-63; unsigned a[32]={0}; int k=0;
  for(int j=1;j<n;j++)for(int i=0;i<j;i++,k++) if(((s[1+k/6]-63)>>(5-k%6))&1){a[i]|=1u<<j;a[j]|=1u<<i;}
  int ok=1,tw=0;
  for(int j=1;j<n&&ok;j++)for(int i=0;i<j;i++){ int e=(a[i]>>j)&1; int c=(a[i]&a[j])!=0; if(e==c){ok=0;break;} if(a[i]==a[j])tw=1; }
  if(ok) printf("%s %d\n",s,!tw);
 } return 0;}
