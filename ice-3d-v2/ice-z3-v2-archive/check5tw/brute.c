/* check5tw/brute.c -- TWISTED copy of check4/brute.c (2026-12-07).
 * Only change: wrap column edges (i,k-1)-((i-tb) mod m,0); layer Z^2/<(m,0),(tb,k)>.
 *  brute T m k tb a b       : T(a,b) for the twisted m x k layer (bit s=i+m*j)
 *  brute euler m k tb n     : # Eulerian orientations of the layer x (Z/n) multigraph
 *  brute Tsector m k tb p   : full sector-p matrix via brute T(a,b), colex order
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int NV, NE, eu[4096], ev[4096], target[4096], indeg[4096], rem[4096], last[4096];
static u64 cnt; static int TB;
static void dfs(int e){
  if(e==NE){cnt++;return;}
  int u=eu[e], v=ev[e];
  for(int o=0;o<2;o++){ /* o=0: u->v (v gets in), o=1: v->u */
    int h = o? u: v;
    indeg[h]++; rem[u]--; rem[v]--;
    int ok=1;
    if(indeg[u]>target[u]||indeg[u]+rem[u]<target[u]) ok=0;
    if(indeg[v]>target[v]||indeg[v]+rem[v]<target[v]) ok=0;
    if(ok) dfs(e+1);
    indeg[h]--; rem[u]++; rem[v]++;
  }
}
static void addedge(int u,int v){ eu[NE]=u; ev[NE]=v; NE++; rem[u]++; rem[v]++; }
static void layer_edges(int m,int k,int off){
  for(int j=0;j<k;j++)for(int i=0;i<m;i++){ int s=i+m*j; addedge(off+s, off+((i+1)%m)+m*j); }
  for(int j=0;j<k;j++)for(int i=0;i<m;i++){ int s=i+m*j; if(j<k-1) addedge(off+s, off+i+m*(j+1)); else addedge(off+s, off+((i-TB)%m+m)%m); }
}
static u64 bruteT(int m,int k,u64 a,u64 b){
  NE=0; NV=m*k; memset(rem,0,sizeof rem); memset(indeg,0,sizeof indeg);
  layer_edges(m,k,0);
  for(int s=0;s<NV;s++){ target[s]=2-(int)((a>>s)&1)+(int)((b>>s)&1); }
  cnt=0; dfs(0); return cnt;
}
static u64 BIN[65][65];
int main(int argc,char**argv){
  for(int n=0;n<=64;n++){BIN[n][0]=1;for(int r=1;r<=n;r++)BIN[n][r]=BIN[n-1][r-1]+(r<=n-1?BIN[n-1][r]:0);}
  int m=atoi(argv[2]),k=atoi(argv[3]); TB=atoi(argv[4]); for(int t=4;t<argc-1;t++) argv[t]=argv[t+1]; argc--;
  if(!strcmp(argv[1],"T")){ printf("%llu\n",(unsigned long long)bruteT(m,k,strtoull(argv[4],0,0),strtoull(argv[5],0,0))); return 0; }
  if(!strcmp(argv[1],"euler")){ int n=atoi(argv[4]); NE=0; NV=m*k*n; memset(rem,0,sizeof rem);
    /* order: layer by layer, horizontal then vertical edges to next layer (good for pruning) */
    for(int l=0;l<n;l++){ layer_edges(m,k,l*m*k); for(int s=0;s<m*k;s++) addedge(l*m*k+s, ((l+1)%n)*m*k+s); }
    for(int v=0;v<NV;v++) target[v]=3;
    cnt=0; dfs(0); printf("%llu\n",(unsigned long long)cnt); return 0; }
  if(!strcmp(argv[1],"Tsector")){ int p=atoi(argv[4]); int N=m*k; u64 sz=BIN[N][p]; u64 *xs=malloc(8*sz); u64 c=0;
    /* enumerate popcount-p masks in colex order = increasing integer order */
    for(u64 x=0;x<(1ULL<<N);x++) if(__builtin_popcountll(x)==p) xs[c++]=x;
    for(u64 r=0;r<sz;r++){ for(u64 cc=0;cc<sz;cc++){ printf("%llu%c",(unsigned long long)bruteT(m,k,xs[r],xs[cc]),cc+1<sz?' ':'\n'); } }
    return 0; }
  return 1;
}
