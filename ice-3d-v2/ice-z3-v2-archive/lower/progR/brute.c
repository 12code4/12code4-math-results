// count orientations of a graph (with dangling edges, v=-1) with in-degree 3 at every vertex. DFS with pruning.
#include <stdio.h>
#include <stdlib.h>
int nv, ne, eu[4096], ev[4096], in_[512], out_[512], deg[512], rem[512];
long long cnt=0;
void dfs(int k){
  if(k==ne){ cnt++; return; }
  int u=eu[k], v=ev[k];
  for(int o=0;o<2;o++){
    // o=1: u->v (into v, out of u); o=0: v->u
    int ok=1;
    if(o){ out_[u]++; if(v>=0) in_[v]++; } else { in_[u]++; if(v>=0) out_[v]++; }
    rem[u]--; if(v>=0) rem[v]--;
    if(in_[u]>3||out_[u]>3) ok=0;
    if(v>=0 && (in_[v]>3||out_[v]>3)) ok=0;
    if(ok) dfs(k+1);
    rem[u]++; if(v>=0) rem[v]++;
    if(o){ out_[u]--; if(v>=0) in_[v]--; } else { in_[u]--; if(v>=0) out_[v]--; }
  }
}
int main(){ scanf("%d %d",&nv,&ne); for(int k=0;k<ne;k++) scanf("%d %d",&eu[k],&ev[k]); dfs(0); printf("%lld\n",cnt); }
