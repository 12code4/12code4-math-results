/* glue.c -- indep4 (2026-12): exact boundary-partition law of a region given as a
 * sequence of "cells" (bond edges, unit tiles, random-partition pieces), by a
 * frontier DP over connectivity states, with all weights as integers reduced
 * modulo several primes < 2^62 (Montgomery arithmetic).  Output: for every final
 * boundary partition (in the region's cyclic boundary order, canonical RGS) the
 * Garner mixed-radix digits of its exact integer numerator.
 *
 * Written from scratch for the independent re-check; shares no code with the lab.
 *
 * Input (text, whitespace separated):
 *   NP  p_1 .. p_NP                       primes (odd, < 2^62)
 *   NV                                    number of vertices (ids 0..NV-1)
 *   NB  b_0 .. b_{NB-1}                   boundary vertices, cyclic order
 *   NT  then per type: k m, then m lines: k ints (RGS over the k terminals), NP residues
 *   NC  then per cell: type k v_0 .. v_{k-1}
 * Output (binary file argv[2]):
 *   int64 NS, int64 NB, int64 NP, then NS records: uint64 packed RGS (4 bits per
 *   boundary position), NP uint64 Garner digits d_0..d_{NP-1}
 *   (numerator = d_0 + m_0 (d_1 + m_1 (d_2 + ...))).
 * Stage sizes go to stderr.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef unsigned __int128 u128;
#define MAXS 24      /* max active slots (5 bits each in a 128-bit key) */
#define MAXP 64

static int NP; static uint64_t P[MAXP], PINV[MAXP], R2[MAXP];

static uint64_t mulmod_slow(uint64_t a, uint64_t b, uint64_t m){ return (uint64_t)(((u128)a*b)%m); }
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m){ uint64_t r=1%m; a%=m; while(e){ if(e&1) r=mulmod_slow(r,a,m); a=mulmod_slow(a,a,m); e>>=1;} return r; }
static inline uint64_t redc(u128 T, int j){ uint64_t m=(uint64_t)T*PINV[j]; u128 t=(T+(u128)m*P[j])>>64; uint64_t r=(uint64_t)t; return r>=P[j]? r-P[j]: r; }
static inline uint64_t mont(uint64_t a, uint64_t bR, int j){ return redc((u128)a*bR, j); }

static void *xmalloc(size_t n){ void *p=malloc(n?n:1); if(!p){ fprintf(stderr,"out of memory (%zu)\n",n); exit(2);} return p; }
static void *xrealloc(void *q, size_t n){ void *p=realloc(q,n?n:1); if(!p){ fprintf(stderr,"out of memory (%zu)\n",n); exit(2);} return p; }

/* ---------- state table ---------- */
typedef struct { u128 *key; uint64_t *val; size_t n, capn; uint32_t *ht; size_t hcap; } Tab;
static size_t hashk(u128 k){ uint64_t a=(uint64_t)k, b=(uint64_t)(k>>64); uint64_t h=a*0x9E3779B97F4A7C15ULL ^ (b+0x632BE59BD9B4E019ULL)*0xC2B2AE3D27D4EB4FULL; h^=h>>29; h*=0xBF58476D1CE4E5B9ULL; h^=h>>32; return (size_t)h; }
static void tab_init(Tab *t){ t->n=0; t->capn=1024; t->key=xmalloc(t->capn*sizeof(u128)); t->val=xmalloc(t->capn*NP*8); t->hcap=4096; t->ht=xmalloc(t->hcap*4); memset(t->ht,0,t->hcap*4); }
static void tab_free(Tab *t){ free(t->key); free(t->val); free(t->ht); }
static void tab_rehash(Tab *t){ free(t->ht); t->hcap*=2; t->ht=xmalloc(t->hcap*4); memset(t->ht,0,t->hcap*4); size_t mask=t->hcap-1; for(size_t i=0;i<t->n;i++){ size_t h=hashk(t->key[i])&mask; while(t->ht[h]) h=(h+1)&mask; t->ht[h]=(uint32_t)(i+1);} }
static uint64_t *tab_get(Tab *t, u128 k){
  size_t mask=t->hcap-1, h=hashk(k)&mask;
  while(t->ht[h]){ size_t i=t->ht[h]-1; if(t->key[i]==k) return t->val+i*NP; h=(h+1)&mask; }
  if(t->n>=0xFFFFFFF0u){ fprintf(stderr,"too many states\n"); exit(2);}
  if(t->n==t->capn){ t->capn*=2; t->key=xrealloc(t->key,t->capn*sizeof(u128)); t->val=xrealloc(t->val,t->capn*NP*8); }
  size_t i=t->n++; t->key[i]=k; memset(t->val+i*NP,0,NP*8); t->ht[h]=(uint32_t)(i+1);
  if(2*t->n>t->hcap){ tab_rehash(t); }
  return t->val+i*NP;
}

/* ---------- cell types ---------- */
typedef struct { int k, m; int *rgs; uint64_t *wR; } Type;

int main(int argc, char **argv){
  if(argc<3){ fprintf(stderr,"usage: glue in.txt out.bin\n"); return 1; }
  FILE *f=fopen(argv[1],"r"); if(!f){ perror("in"); return 1; }
  #define RD(x) do{ if(fscanf(f,"%lld",&(x))!=1){ fprintf(stderr,"parse error\n"); return 1;} }while(0)
  long long t_;
  RD(t_); NP=(int)t_; if(NP<1||NP>MAXP){ fprintf(stderr,"bad NP\n"); return 1; }
  for(int j=0;j<NP;j++){ unsigned long long q; if(fscanf(f,"%llu",&q)!=1) return 1; P[j]=q;
    if(!(q&1) || q>=(1ULL<<62)){ fprintf(stderr,"bad prime\n"); return 1; }
    uint64_t inv=1; for(int i=0;i<7;i++) inv*=2-q*inv; /* inv = q^{-1} mod 2^64 */
    if(inv*q!=1){ fprintf(stderr,"inv fail\n"); return 1; }
    PINV[j]=(uint64_t)0-inv;
    uint64_t r=(uint64_t)(((u128)1<<64)%q); R2[j]=mulmod_slow(r,r,q); }
  long long NV; RD(NV);
  long long NB; RD(NB); if(NB>16){ fprintf(stderr,"NB>16\n"); return 1; }
  int *bnd=xmalloc(NB*sizeof(int)); int *isb=xmalloc(NV*sizeof(int)); memset(isb,0,NV*sizeof(int));
  for(int i=0;i<NB;i++){ RD(t_); bnd[i]=(int)t_; isb[bnd[i]]=1; }
  long long NT; RD(NT); Type *T=xmalloc(NT*sizeof(Type));
  for(int a=0;a<NT;a++){ long long k,m; RD(k); RD(m); T[a].k=(int)k; T[a].m=(int)m;
    T[a].rgs=xmalloc(k*m*sizeof(int)); T[a].wR=xmalloc(m*NP*8);
    for(int o=0;o<m;o++){ for(int i=0;i<k;i++){ RD(t_); T[a].rgs[o*k+i]=(int)t_; }
      for(int j=0;j<NP;j++){ unsigned long long r; if(fscanf(f,"%llu",&r)!=1) return 1; if(r>=P[j]){ fprintf(stderr,"residue not reduced\n"); return 1;} T[a].wR[o*NP+j]=mont(r,R2[j],j); } } }
  long long NCELL; RD(NCELL);
  int *ctype=xmalloc(NCELL*sizeof(int)); int **cv=xmalloc(NCELL*sizeof(int*));
  int *last=xmalloc(NV*sizeof(int)); for(int v=0;v<NV;v++) last[v]=-1;
  for(int c=0;c<NCELL;c++){ RD(t_); ctype[c]=(int)t_; int k=T[ctype[c]].k; long long kk; RD(kk); if(kk!=k){ fprintf(stderr,"cell arity mismatch\n"); return 1;}
    cv[c]=xmalloc(k*sizeof(int)); for(int i=0;i<k;i++){ RD(t_); cv[c][i]=(int)t_; last[cv[c][i]]=c; } }
  fclose(f);
  for(int i=0;i<NB;i++) if(last[bnd[i]]<0){ fprintf(stderr,"boundary vertex in no cell\n"); return 1; }

  /* active slots */
  int act[MAXS], na=0;
  Tab cur; tab_init(&cur);
  { uint64_t *v=tab_get(&cur,(u128)0); for(int j=0;j<NP;j++) v[j]=1%P[j]; }  /* empty state, value 1 */
  int *slotof=xmalloc(NV*sizeof(int)); for(int v=0;v<NV;v++) slotof[v]=-1;
  size_t peak=1;
  for(int c=0;c<NCELL;c++){
    Type *ty=&T[ctype[c]]; int k=ty->k;
    /* extended slot list */
    int ext[MAXS+8], ne=na; for(int i=0;i<na;i++) ext[i]=act[i];
    int tslot[16];
    for(int i=0;i<k;i++){ int v=cv[c][i]; if(slotof[v]<0){ if(ne>=MAXS+8){ fprintf(stderr,"too many slots\n"); return 1;} slotof[v]=ne; ext[ne++]=v; } tslot[i]=slotof[v]; }
    /* surviving slots after the cell */
    int keep[MAXS+8], nk=0; for(int i=0;i<ne;i++){ int v=ext[i]; if(isb[v] || last[v]>c) keep[nk++]=i; }
    if(nk>MAXS){ fprintf(stderr,"active set too large (%d)\n",nk); return 1; }
    /* merge pairs per outcome */
    int *mp=xmalloc(ty->m*16*2*sizeof(int)), *nmp=xmalloc(ty->m*sizeof(int));
    for(int o=0;o<ty->m;o++){ int first[16]; for(int i=0;i<16;i++) first[i]=-1; nmp[o]=0;
      for(int i=0;i<k;i++){ int b=ty->rgs[o*k+i]; if(first[b]<0) first[b]=i; else { mp[(o*16+nmp[o])*2]=tslot[first[b]]; mp[(o*16+nmp[o])*2+1]=tslot[i]; nmp[o]++; } } }
    Tab nxt; tab_init(&nxt);
    for(size_t s=0;s<cur.n;s++){
      u128 key=cur.key[s]; int lab[MAXS+8]; int nlab=0;
      for(int i=0;i<na;i++){ lab[i]=(int)((key>>(5*i))&31); if(lab[i]+1>nlab) nlab=lab[i]+1; }
      for(int i=na;i<ne;i++) lab[i]=nlab++;
      const uint64_t *v=cur.val+s*NP;
      for(int o=0;o<ty->m;o++){
        int par[MAXS+16]; for(int l=0;l<nlab;l++) par[l]=l;
        for(int q=0;q<nmp[o];q++){ int a=lab[mp[(o*16+q)*2]], b=lab[mp[(o*16+q)*2+1]];
          while(par[a]!=a) a=par[a]; while(par[b]!=b) b=par[b]; if(a!=b){ if(a<b) par[b]=a; else par[a]=b; } }
        int ren[MAXS+16]; for(int l=0;l<nlab;l++) ren[l]=-1; int nb=0; u128 nk2=0;
        for(int i=0;i<nk;i++){ int l=lab[keep[i]]; while(par[l]!=l) l=par[l]; if(ren[l]<0) ren[l]=nb++; nk2|=((u128)ren[l])<<(5*i); }
        uint64_t *nv=tab_get(&nxt,nk2); const uint64_t *w=ty->wR+o*NP;
        for(int j=0;j<NP;j++){ uint64_t x=nv[j]+mont(v[j],w[j],j); nv[j]= x>=P[j]? x-P[j]: x; }
      }
    }
    free(mp); free(nmp);
    tab_free(&cur); cur=nxt;
    for(int i=0;i<ne;i++) slotof[ext[i]]=-1;
    na=nk; for(int i=0;i<nk;i++){ act[i]=ext[keep[i]]; slotof[act[i]]=i; }
    if(cur.n>peak) peak=cur.n;
    fprintf(stderr,"cell %d (type %d, k=%d, m=%d): %zu states, %d active\n",c,ctype[c],k,ty->m,cur.n,na);
  }
  if(na!=NB){ fprintf(stderr,"final active %d != NB\n",na); return 1; }
  int pos[16]; for(int i=0;i<NB;i++){ pos[i]=-1; for(int s=0;s<na;s++) if(act[s]==bnd[i]) pos[i]=s; if(pos[i]<0){ fprintf(stderr,"boundary missing\n"); return 1;} }
  /* Garner constants: inv[i][j] = m_j^{-1} mod m_i (j<i) */
  uint64_t inv[MAXP][MAXP];
  for(int i=0;i<NP;i++) for(int j=0;j<i;j++){ uint64_t mj=P[j]%P[i]; if(!mj){ fprintf(stderr,"repeated prime\n"); return 1;} inv[i][j]=powmod(mj,P[i]-2,P[i]); }
  FILE *g=fopen(argv[2],"wb"); int64_t hdr[3]={(int64_t)cur.n,NB,NP}; fwrite(hdr,8,3,g);
  uint64_t *rec=xmalloc((1+NP)*8);
  for(size_t s=0;s<cur.n;s++){
    u128 key=cur.key[s]; int ren[32]; for(int l=0;l<32;l++) ren[l]=-1; int nb=0; uint64_t pk=0;
    for(int i=0;i<NB;i++){ int l=(int)((key>>(5*pos[i]))&31); if(ren[l]<0) ren[l]=nb++; pk|=((uint64_t)ren[l])<<(4*i); }
    rec[0]=pk; const uint64_t *v=cur.val+s*NP;
    for(int i=0;i<NP;i++){ uint64_t t=v[i]; for(int j=0;j<i;j++){ uint64_t dj=rec[1+j]%P[i]; t= t>=dj? t-dj : t+P[i]-dj; t=mulmod_slow(t,inv[i][j],P[i]); } rec[1+i]=t; }
    fwrite(rec,8,1+NP,g);
  }
  fclose(g);
  fprintf(stderr,"final: %zu states (peak %zu)\n",cur.n,peak);
  return 0;
}
