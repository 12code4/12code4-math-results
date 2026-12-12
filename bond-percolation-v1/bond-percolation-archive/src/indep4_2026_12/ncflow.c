/* ncflow.c -- indep4 (2026-12).  Written from scratch for the independent re-check.
 *
 *   ncflow poset n nodes.bin arcs.bin
 *       Enumerates NC(n) (non-crossing partitions of 0..n-1 in cyclic order) as
 *       canonical RGS packed 4 bits/element (uint64), and all cover arcs x -> y
 *       (y = x with two blocks merged, y non-crossing).  arcs.bin: uint32 pairs.
 *
 *   ncflow flow nodes.bin arcs.bin W.bin bottom flow.bin cut.bin
 *       W.bin: int64 per node.  Network without the bottom node: source -> x with
 *       capacity -W_x (W_x<0), x -> sink with capacity W_x (W_x>0), cover arcs with
 *       infinite capacity.  Dinic max-flow.  Writes the flow on every cover arc
 *       (int64, 0 on arcs out of the bottom) and the source side of a min cut
 *       (one byte per node).  Prints demand and max-flow.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static void *xmalloc(size_t n){ void *p=malloc(n?n:1); if(!p){ fprintf(stderr,"oom %zu\n",n); exit(2);} return p; }

static int n;
static uint64_t *nodes; static size_t nn, capn;

static int is_nc(const int *lab, int m){ /* stack test on an RGS of length m */
  int lastpos[32]; int nb=0; for(int i=0;i<m;i++){ if(lab[i]+1>nb) nb=lab[i]+1; lastpos[lab[i]]=i; }
  int st[32], sp=0, seen[32]; memset(seen,0,sizeof(seen));
  for(int i=0;i<m;i++){ int b=lab[i];
    if(!seen[b]){ seen[b]=1; st[sp++]=b; }
    else { if(sp==0||st[sp-1]!=b) return 0; }
    if(lastpos[b]==i){ if(sp==0||st[sp-1]!=b) return 0; sp--; } }
  return 1;
}
static void gen(int *lab, int i, int nb, int *st, int sp){
  if(i==n){ uint64_t pk=0; for(int j=0;j<n;j++) pk|=((uint64_t)lab[j])<<(4*j);
    if(nn==capn){ capn*=2; nodes=realloc(nodes,capn*8); if(!nodes) exit(2);} nodes[nn++]=pk; return; }
  int my[32]; memcpy(my,st,sp*sizeof(int));   /* private copy: deeper calls overwrite st */
  /* new block */
  lab[i]=nb; my[sp]=nb; gen(lab,i+1,nb+1,my,sp+1);
  /* join a block on the stack: blocks above it get closed */
  for(int q=sp-1;q>=0;q--){ int cp[32]; memcpy(cp,my,(q+1)*sizeof(int)); lab[i]=my[q]; gen(lab,i+1,nb,cp,q+1); }
}
/* hash of packed RGS -> index */
static uint32_t *ht; static size_t hcap;
static size_t hh(uint64_t k){ k^=k>>31; k*=0x9E3779B97F4A7C15ULL; k^=k>>29; return (size_t)k; }
static void hput(uint64_t k, uint32_t i){ size_t m=hcap-1,h=hh(k)&m; while(ht[h]) h=(h+1)&m; ht[h]=i+1; }
static int64_t hget(uint64_t k){ size_t m=hcap-1,h=hh(k)&m; while(ht[h]){ if(nodes[ht[h]-1]==k) return ht[h]-1; h=(h+1)&m;} return -1; }
static void load_nodes(const char *fn){ FILE *f=fopen(fn,"rb"); if(!f){perror(fn);exit(1);} fseek(f,0,SEEK_END); nn=ftell(f)/8; fseek(f,0,SEEK_SET); nodes=xmalloc(nn*8); if(fread(nodes,8,nn,f)!=nn) exit(1); fclose(f); }

/* ---------------- Dinic ---------------- */
static int64_t NV_; static int64_t *head; static int32_t *to; static int64_t *cap; static int64_t *rv; static int64_t ne_;
static int32_t *lvl; static int64_t *it;
static const int64_t INF=(int64_t)1<<62;
static int64_t dfs(int32_t u, int32_t t, int64_t f){
  if(u==t) return f;
  for(int64_t *e=&it[u]; *e<head[u+1]; (*e)++){
    int64_t a=*e; int32_t v=to[a];
    if(cap[a]>0 && lvl[v]==lvl[u]+1){ int64_t d=dfs(v,t, f<cap[a]?f:cap[a]); if(d>0){ cap[a]-=d; cap[rv[a]]+=d; return d; } }
  }
  return 0;
}

int main(int argc, char **argv){
  if(argc>=5 && !strcmp(argv[1],"poset")){
    n=atoi(argv[2]); if(n<1||n>16) return 1;
    capn=1<<20; nodes=xmalloc(capn*8); nn=0; int lab[32], st[32];
    gen(lab,0,0,st,0);
    hcap=1; while(hcap<4*nn) hcap<<=1; ht=xmalloc(hcap*4); memset(ht,0,hcap*4);
    for(size_t i=0;i<nn;i++){ if(hget(nodes[i])>=0){ fprintf(stderr,"duplicate\n"); return 1;} hput(nodes[i],(uint32_t)i); }
    FILE *fa=fopen(argv[4],"wb"); size_t na=0; uint32_t buf[2];
    for(size_t i=0;i<nn;i++){
      int l[32]; int nb=0; for(int j=0;j<n;j++){ l[j]=(int)((nodes[i]>>(4*j))&15); if(l[j]+1>nb) nb=l[j]+1; }
      if(!is_nc(l,n)){ fprintf(stderr,"generated crossing partition\n"); return 1; }
      for(int a=0;a<nb;a++) for(int b=a+1;b<nb;b++){
        int m[32], ren[32]; for(int q=0;q<32;q++) ren[q]=-1; int c=0;
        for(int j=0;j<n;j++){ int x=l[j]==b? a: l[j]; if(ren[x]<0) ren[x]=c++; m[j]=ren[x]; }
        if(!is_nc(m,n)) continue;
        uint64_t pk=0; for(int j=0;j<n;j++) pk|=((uint64_t)m[j])<<(4*j);
        int64_t y=hget(pk); if(y<0){ fprintf(stderr,"merge not found\n"); return 1; }
        buf[0]=(uint32_t)i; buf[1]=(uint32_t)y; fwrite(buf,4,2,fa); na++; }
    }
    fclose(fa);
    FILE *fn=fopen(argv[3],"wb"); fwrite(nodes,8,nn,fn); fclose(fn);
    printf("n=%d nodes=%zu arcs=%zu\n",n,nn,na); return 0;
  }
  if(argc>=8 && !strcmp(argv[1],"flow")){
    load_nodes(argv[2]);
    FILE *fa=fopen(argv[3],"rb"); fseek(fa,0,SEEK_END); size_t na=ftell(fa)/8; fseek(fa,0,SEEK_SET);
    uint32_t *arc=xmalloc(na*8); if(fread(arc,8,na,fa)!=na) return 1; fclose(fa);
    int64_t *W=xmalloc(nn*8); FILE *fw=fopen(argv[4],"rb"); if(fread(W,8,nn,fw)!=nn) return 1; fclose(fw);
    int64_t bottom=atoll(argv[5]);
    int32_t S=(int32_t)nn, T=(int32_t)nn+1; NV_=nn+2;
    /* count arcs */
    int64_t *deg=xmalloc((NV_+1)*8); memset(deg,0,(NV_+1)*8);
    int64_t m=0; __int128 demand=0, supply=0;
    for(size_t x=0;x<nn;x++){ if((int64_t)x==bottom) continue; if(W[x]<0){ deg[S]++; deg[x]++; m++; demand+=-(__int128)W[x]; } else if(W[x]>0){ deg[x]++; deg[T]++; m++; supply+=W[x]; } }
    for(size_t e=0;e<na;e++){ if(arc[2*e]==bottom) continue; deg[arc[2*e]]++; deg[arc[2*e+1]]++; m++; }
    if(demand>=((__int128)1<<61) || supply>=((__int128)1<<61)){ fprintf(stderr,"weights too large for int64 guard\n"); return 1; }
    head=xmalloc((NV_+1)*8); head[0]=0; for(int64_t v=0;v<NV_;v++) head[v+1]=head[v]+deg[v];
    ne_=head[NV_]; to=xmalloc(ne_*4); cap=xmalloc(ne_*8); rv=xmalloc(ne_*8);
    int64_t *fill=xmalloc(NV_*8); for(int64_t v=0;v<NV_;v++) fill[v]=head[v];
    int64_t *apos=xmalloc(na*8);
    #define ADD(u,v,c,store) do{ int64_t a_=fill[u]++, b_=fill[v]++; to[a_]=(v); cap[a_]=(c); to[b_]=(u); cap[b_]=0; rv[a_]=b_; rv[b_]=a_; store; }while(0)
    for(size_t x=0;x<nn;x++){ if((int64_t)x==bottom) continue; if(W[x]<0) ADD(S,(int32_t)x,-W[x],(void)0); else if(W[x]>0) ADD((int32_t)x,T,W[x],(void)0); }
    for(size_t e=0;e<na;e++){ apos[e]=-1; if(arc[2*e]==bottom) continue; ADD((int32_t)arc[2*e],(int32_t)arc[2*e+1],INF,apos[e]=a_); }
    lvl=xmalloc(NV_*4); it=xmalloc(NV_*8); int32_t *q=xmalloc(NV_*4);
    int64_t flow=0; int phases=0;
    for(;;){
      for(int64_t v=0;v<NV_;v++) lvl[v]=-1; lvl[S]=0; int64_t qh=0,qt=0; q[qt++]=S;
      while(qh<qt){ int32_t u=q[qh++]; for(int64_t a=head[u];a<head[u+1];a++) if(cap[a]>0 && lvl[to[a]]<0){ lvl[to[a]]=lvl[u]+1; q[qt++]=to[a]; } }
      if(lvl[T]<0) break;
      phases++;
      for(int64_t v=0;v<NV_;v++) it[v]=head[v];
      for(;;){ int64_t d=dfs(S,T,INF); if(!d) break; flow+=d; }
    }
    /* outputs */
    int64_t *fl=xmalloc(na*8); for(size_t e=0;e<na;e++) fl[e]= apos[e]<0? 0 : cap[rv[apos[e]]];
    FILE *ff=fopen(argv[6],"wb"); fwrite(fl,8,na,ff); fclose(ff);
    uint8_t *cut=xmalloc(nn); for(size_t x=0;x<nn;x++) cut[x]=(lvl[x]>=0);
    FILE *fc=fopen(argv[7],"wb"); fwrite(cut,1,nn,fc); fclose(fc);
    printf("demand=%lld maxflow=%lld phases=%d %s\n",(long long)demand,(long long)flow,phases, flow==(int64_t)demand?"FEASIBLE":"INFEASIBLE");
    return 0;
  }
  fprintf(stderr,"usage\n"); return 1;
}
