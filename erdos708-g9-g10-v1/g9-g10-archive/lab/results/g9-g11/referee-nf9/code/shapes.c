/* Independent count of band-prime shapes for Gamma_2^(9): multisets of 9 edges (loops allowed) on k<=6
   vertices, every vertex in >=3 edges (a loop counts once: one holder), up to relabelling. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define E 9
static int ea[21],eb[21],ne=0;
static int perms[720][6],np=0;
typedef struct {unsigned long long key; int k;} ent;
static ent *tab; static size_t cap=1<<22, cnt=0;
static int byk[7];
static void ins(unsigned long long key,int k){ size_t h=(key*0x9E3779B97F4A7C15ULL)>>(64-22);
  while(tab[h].k){ if(tab[h].key==key) return; h=(h+1)&(cap-1);} tab[h].key=key; tab[h].k=k; cnt++; byk[k]++; }
static int eid[6][6];
static void genperm(int *a,int l,int n){ if(l==n){memcpy(perms[np++],a,sizeof(int)*6);return;}
  for(int i=l;i<n;i++){int t=a[l];a[l]=a[i];a[i]=t;genperm(a,l+1,n);t=a[l];a[l]=a[i];a[i]=t;} }
static int S[E]; static long long labelled=0;
static void check(void){
  int deg[6]={0},used=0;
  for(int i=0;i<E;i++){deg[ea[S[i]]]++; if(eb[S[i]]!=ea[S[i]]) deg[eb[S[i]]]++;}
  int k=0; for(int v=0;v<6;v++) if(deg[v]) k=v+1;
  for(int v=0;v<k;v++){ if(!deg[v]) return; if(deg[v]<3) return; }
  labelled++;
  /* canonical: min over perms of the k used vertices of sorted edge-id list encoded base 21 */
  unsigned long long best=~0ULL;
  int a[6]={0,1,2,3,4,5};
  for(int pi=0;pi<np;pi++){ int *p=perms[pi]; int ok=1; for(int v=k;v<6;v++) if(p[v]!=v){ok=0;break;} if(!ok) continue;
    int ids[E]; for(int i=0;i<E;i++){int x=p[ea[S[i]]],y=p[eb[S[i]]]; if(x>y){int t=x;x=y;y=t;} ids[i]=eid[x][y];}
    for(int i=1;i<E;i++){int t=ids[i],j=i-1; while(j>=0&&ids[j]>t){ids[j+1]=ids[j];j--;} ids[j+1]=t;}
    unsigned long long key=0; for(int i=0;i<E;i++) key=key*21+ids[i];
    if(key<best) best=key; }
  ins(best,k);
}
static void rec(int pos,int from){ if(pos==E){check();return;} for(int e=from;e<ne;e++){S[pos]=e;rec(pos+1,e);} }
int main(void){ for(int i=0;i<6;i++) for(int j=i;j<6;j++){ea[ne]=i;eb[ne]=j;eid[i][j]=ne;ne++;}
  int a[6]={0,1,2,3,4,5}; genperm(a,0,6); tab=calloc(cap,sizeof(ent));
  rec(0,0);
  int simple=0; /* count shapes with no repeated edge: recount */
  printf("labelled-prefix survivors %lld, shapes %zu, by k: ",labelled,cnt); for(int k=1;k<=6;k++) printf("%d ",byk[k]); printf("\n");
  size_t nsimple=0; for(size_t h=0;h<cap;h++) if(tab[h].k){ unsigned long long key=tab[h].key; int ids[E]; for(int i=E-1;i>=0;i--){ids[i]=key%21;key/=21;} int rep=0; for(int i=1;i<E;i++) if(ids[i]==ids[i-1]) rep=1; if(!rep) nsimple++; }
  printf("shapes with no repeated edge: %zu\n",nsimple); return 0; }
