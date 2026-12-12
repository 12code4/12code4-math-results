/* Independent forward DP: NBW closed walks of length n at 0 in Z^d avoiding taboo set A,
   last step != -e. Points with l1 <= R enumerated; counts in unsigned __int128. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
static int d, R, NP; static signed char *pts; static int *nb;
static int find(signed char *p){ /* binary search on lexicographic order */
  int lo=0,hi=NP-1; while(lo<=hi){int m=(lo+hi)/2; int c=memcmp(pts+(size_t)m*d,p,d); if(!c) return m; if(c<0) lo=m+1; else hi=m-1;} return -1; }
static int cnt; static signed char cur[16];
static void gen(int i,int rem,int store){ if(i==d){ if(store) memcpy(pts+(size_t)cnt*d,cur,d); cnt++; return;}
  for(int v=-rem; v<=rem; v++){ cur[i]=(signed char)v; gen(i+1,rem-abs(v),store);} }
static void print128(u128 x){ char b[64]; int k=63; b[k]=0; if(!x){printf("0");return;} while(x){b[--k]='0'+(int)(x%10); x/=10;} printf("%s",b+k); }
int main(int argc,char**argv){
  d=atoi(argv[1]); int nmax=atoi(argv[2]); R=nmax/2;
  cnt=0; gen(0,R,0); NP=cnt; pts=malloc((size_t)NP*d); cnt=0; gen(0,R,1);
  /* gen order: coordinate 0 from -R up, lexicographic as signed chars -> memcmp works only if order matches; sort to be safe */
  /* simple check of ordering */
  for(int i=1;i<NP;i++) if(memcmp(pts+(size_t)(i-1)*d,pts+(size_t)i*d,d)>=0){ /* signed vs unsigned memcmp mismatch: fall back to qsort */ 
     int cmp(const void*a,const void*b){return memcmp(a,b,d);} qsort(pts,NP,d,cmp); break; }
  int D2=2*d; nb=malloc(sizeof(int)*(size_t)NP*D2); int *l1=malloc(sizeof(int)*NP);
  signed char q[16];
  for(int i=0;i<NP;i++){ int s=0; for(int j=0;j<d;j++) s+=abs(pts[(size_t)i*d+j]); l1[i]=s;
    for(int k=0;k<D2;k++){ memcpy(q,pts+(size_t)i*d,d); q[k/2]+= (k%2)?-1:1; nb[(size_t)i*D2+k]= (abs(q[k/2])>R)?-1:find(q);} }
  signed char z[16]; memset(z,0,d); int org=find(z);
  /* classes: name, taboo points (in first 3 axes), e=(axis,sign) or none */
  struct {const char*nm; int na; int A[2][3]; int eax,esg;} C[7]={
   {"L",0,{{0}},-1,0},
   {"SS",2,{{-1,0,0},{-2,0,0}},0,1},
   {"ST",2,{{-1,0,0},{-2,0,0}},1,1},
   {"TS",2,{{0,-1,0},{-1,-1,0}},1,1},
   {"TT1",2,{{0,-1,0},{-1,-1,0}},0,1},
   {"TT2",2,{{0,-1,0},{-1,-1,0}},0,-1},
   {"TT3",2,{{0,-1,0},{-1,-1,0}},2,1}};
  size_t S=(size_t)NP*D2; u128 *a=malloc(S*sizeof(u128)), *b=malloc(S*sizeof(u128));
  char *tab=malloc(NP);
  for(int c=0;c<7;c++){
    memset(tab,0,NP);
    for(int t=0;t<C[c].na;t++){ memset(q,0,d); for(int j=0;j<3;j++) q[j]=(signed char)C[c].A[t][j]; int id=find(q); if(id>=0) tab[id]=1; }
    for(int n=4;n<=nmax;n+=2){
      memset(a,0,S*sizeof(u128));
      /* first step from origin, any direction */
      for(int k=0;k<D2;k++){ int p=nb[(size_t)org*D2+k]; if(p>=0 && !tab[p]) a[(size_t)p*D2+k]+=1; }
      for(int st=1;st<n;st++){ int rem=n-st-1; memset(b,0,S*sizeof(u128));
        for(int i=0;i<NP;i++){ if(l1[i]>st) continue; for(int k=0;k<D2;k++){ u128 v=a[(size_t)i*D2+k]; if(!v) continue;
          for(int k2=0;k2<D2;k2++){ if(k2/2==k/2 && k2!=k) continue; int p=nb[(size_t)i*D2+k2]; if(p<0||tab[p]||l1[p]>rem) continue; b[(size_t)p*D2+k2]+=v; } } }
        u128*t=a;a=b;b=t; }
      u128 tot=0; for(int k=0;k<D2;k++){ if(C[c].eax>=0 && k/2==C[c].eax && ((k%2)?-1:1)==-C[c].esg) continue; tot+=a[(size_t)org*D2+k]; }
      printf("%s %d %d ",C[c].nm,n,d); print128(tot); printf("\n"); fflush(stdout);
    }
  }
  return 0;
}
