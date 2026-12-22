/*
 * mtf_filter.c -- reads graph6 on stdin (geng -tc n) and prints the graphs that
 * are maximal triangle-free (every non-adjacent pair has a common neighbour)
 * and twin-free (no two vertices with equal neighbourhoods).
 * These are the "cores to weight": see RESEARCH.md, Lemma P4.
 */
#include <stdio.h>
#include <string.h>
#include <stdint.h>
int main(void){
  char line[256]; uint32_t a[32]; long long in=0,out=0;
  while(fgets(line,sizeof line,stdin)){
    line[strcspn(line,"\r\n")]=0; if(!line[0]||line[0]=='>')continue; in++;
    int n=line[0]-63; const char*p=line+1; int k=6,val=0;
    memset(a,0,sizeof a);
    for(int j=1;j<n;j++)for(int i=0;i<j;i++){ if(k==6){val=*p++-63;k=0;} if(val>>(5-k)&1){a[i]|=1u<<j;a[j]|=1u<<i;} k++; }
    int ok=1;
    for(int i=0;i<n&&ok;i++)for(int j=i+1;j<n;j++){
      int adj=a[i]>>j&1, c=(a[i]&a[j])!=0;
      if(adj==c || a[i]==a[j]){ok=0;break;}
    }
    if(ok){puts(line);out++;}
  }
  fprintf(stderr,"read %lld kept %lld\n",in,out);
  return 0;
}
