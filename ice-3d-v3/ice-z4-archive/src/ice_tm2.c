/* ice_tm.c -- layer transfer matrix for Eulerian orientations (ice) on Z^d,
   cross-section = finite multigraph G (n sites, every site of layer degree D),
   one vertical edge per site.  T(a,b) = #orientations of G with in-degree
   D/2 - a_s + b_s at every site s.  Tv is computed as a product of edge
   operators on a mixed-radix array (one register per site, value
   z_s = a_s + #decided in-edges, kept in [lo,hi]).
   Usage: ice_tm GRAPHFILE ITERS VECFILE [certify]
   GRAPHFILE: n D m, then m lines "u v" (edge order = processing order).
   VECFILE: binary doubles (2^n), read if present (resume), written after.
   With 'certify': reads VECFILE (must exist), applies T once under
   FE_UPWARD and prints, per popcount sector p, max_a (Tv)(a)/v(a) (rounded up),
   plus min v(a). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <stdint.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

static int n, D, m; static int *eu, *ev;
static double *A, *B; static size_t cap;

typedef struct { int k; int lo, r; int amin,amax,bmin,bmax; } Reg;
static int nA=0, nB=0, Aset[64], Bset[64]; static int *amn,*amx,*bmn,*bmx;

static inline void range_of(Reg *g){
  int k=g->k; int l = D/2 + g->bmin - (D - k); if (l < g->amin) l = g->amin;
  int h = g->amax + k; if (h > D/2 + g->bmax) h = D/2 + g->bmax;
  g->lo = l; g->r = h - l + 1; if (g->r < 1) g->r = 0;
}

/* apply T to A (size 2^n), result in A; uses B as scratch. returns peak size */
static size_t applyT_run(void){
  Reg reg[64]; size_t sz = 1, peak;
  for (int s=0;s<n;s++){ reg[s].k=0; reg[s].amin=amn[s]; reg[s].amax=amx[s]; reg[s].bmin=bmn[s]; reg[s].bmax=bmx[s]; range_of(&reg[s]); sz*=reg[s].r; }
  peak=sz;
  /* register s has stride prod_{t>s} r_t  (site n-1 least significant) */
  for (int e=0;e<m;e++){
    int u=eu[e], v=ev[e]; int p = u<v?u:v, q = u<v?v:u;
    Reg ou=reg[u], ov=reg[v], nu=ou, nv=ov;
    nu.k++; nv.k++; range_of(&nu); range_of(&nv);
    Reg op=reg[p], oq=reg[q], np_=(p==u)?nu:nv, nq=(q==u)?nu:nv;
    size_t inner=1; for(int t=q+1;t<n;t++) inner*=reg[t].r;
    size_t mid=1; for(int t=p+1;t<q;t++) mid*=reg[t].r;
    size_t outer=1; for(int t=0;t<p;t++) outer*=reg[t].r;
    size_t nsz = outer*np_.r*mid*nq.r*inner;
    if (nsz > peak) peak = nsz;
    if (nsz > cap){ fprintf(stderr,"size %zu exceeds cap %zu\n",nsz,cap); exit(2);}
    memset(B,0,nsz*sizeof(double));
    /* two race-free passes: pass 0 = edge p->q (z_q+1), pass 1 = q->p (z_p+1) */
    for (int pass=0; pass<2; pass++){
    #pragma omp parallel for collapse(2) schedule(static)
    for (size_t o=0;o<outer;o++) for (int xp=0;xp<op.r;xp++){
      int zp = op.lo + xp;
      for (size_t md=0; md<mid; md++) for (int xq=0;xq<oq.r;xq++){
        int zq = oq.lo + xq;
        const double *src = A + (((o*op.r+xp)*mid+md)*oq.r+xq)*inner;
        int ap = zp + pass - np_.lo, aq = zq + 1 - pass - nq.lo;
        if (ap>=0 && ap<np_.r && aq>=0 && aq<nq.r){
          double *dst = B + (((o*np_.r+ap)*mid+md)*nq.r+aq)*inner;
          for (size_t i=0;i<inner;i++) dst[i]+=src[i];
        }
      }
    }
    }
    reg[u]=nu; reg[v]=nv; /* note p/q copies refer to same */
    double *t=A; A=B; B=t; sz=nsz;
  }
  for (int s=0;s<n;s++){ if (reg[s].k!=D || reg[s].lo!=D/2+bmn[s] || reg[s].r!=bmx[s]-bmn[s]+1){fprintf(stderr,"site %d degree %d != D\n",s,reg[s].k); exit(3);} }
  return peak;
}


static double *Vin, *Vout;
/* full T application with split sets: Vin (2^n) -> Vout (2^n) */
static size_t applyT_full(void){
  size_t N=(size_t)1<<n, peak=0; memset(Vout,0,N*sizeof(double));
  int inA[64]={0}, inB[64]={0}; for(int i=0;i<nA;i++) inA[Aset[i]]=1; for(int i=0;i<nB;i++) inB[Bset[i]]=1;
  for (size_t al=0; al<((size_t)1<<nA); al++) for (size_t be=0; be<((size_t)1<<nB); be++){
    for(int s=0;s<n;s++){ amn[s]=0; amx[s]=1; bmn[s]=0; bmx[s]=1; }
    for(int i=0;i<nA;i++){ int s=Aset[i]; amn[s]=amx[s]=(al>>i)&1; }
    for(int i=0;i<nB;i++){ int s=Bset[i]; bmn[s]=bmx[s]=(be>>i)&1; }
    /* gather: compressed index over non-A sites (site order, site 0 most significant) */
    size_t Nin=(size_t)1<<(n-nA);
    #pragma omp parallel for schedule(static)
    for (size_t j=0;j<Nin;j++){ size_t i=0; int bit=n-nA-1;
      for(int s=0;s<n;s++){ int x = inA[s] ? amn[s] : (int)((j>>(bit--))&1); i=(i<<1)|x; }
      A[j]=Vin[i]; }
    size_t pk=applyT_run(); if(pk>peak) peak=pk;
    size_t Nout=(size_t)1<<(n-nB);
    #pragma omp parallel for schedule(static)
    for (size_t j=0;j<Nout;j++){ size_t i=0; int bit=n-nB-1;
      for(int s=0;s<n;s++){ int x = inB[s] ? bmn[s] : (int)((j>>(bit--))&1); i=(i<<1)|x; }
      Vout[i]+=A[j]; }
  }
  return peak;
}

int main(int argc, char **argv){
  if (argc<4){ fprintf(stderr,"usage\n"); return 1; }
  FILE *f=fopen(argv[1],"r"); if(!f){perror("graph");return 1;}
  if (fscanf(f,"%d %d %d",&n,&D,&m)!=3) return 1;
  eu=malloc(m*sizeof(int)); ev=malloc(m*sizeof(int));
  for(int e=0;e<m;e++) if(fscanf(f,"%d %d",&eu[e],&ev[e])!=2) return 1;
  { char tag[4]; int k;
    if (fscanf(f,"%3s %d",tag,&k)==2 && tag[0]=='A'){ nA=k; for(int i=0;i<k;i++) if(fscanf(f,"%d",&Aset[i])!=1) return 1;
      if (fscanf(f,"%3s %d",tag,&k)==2 && tag[0]=='B'){ nB=k; for(int i=0;i<k;i++) if(fscanf(f,"%d",&Bset[i])!=1) return 1; } } }
  fclose(f);
  amn=malloc(64*sizeof(int)); amx=malloc(64*sizeof(int)); bmn=malloc(64*sizeof(int)); bmx=malloc(64*sizeof(int));
  fprintf(stderr,"split A=%d B=%d\n",nA,nB);
  int iters=atoi(argv[2]); int certify = (argc>4 && !strcmp(argv[4],"certify"));
  size_t N=(size_t)1<<n;
  cap = getenv("CAP") ? strtoull(getenv("CAP"),0,10) : (N*64 > (1ULL<<24) ? N*64 : (1ULL<<24));
  A=malloc(cap*sizeof(double)); B=malloc(cap*sizeof(double));
  if(!A||!B){fprintf(stderr,"alloc\n");return 1;}
  double *v=malloc(N*sizeof(double));
  FILE *vf=fopen(argv[3],"rb"); int have=0;
  if (vf){ have = fread(v,sizeof(double),N,vf)==N; fclose(vf); }
  if (!have){ if(certify){fprintf(stderr,"no vector\n");return 1;} for(size_t i=0;i<N;i++) v[i]=1.0; }
  int P=n+1; double *mx=calloc(P,sizeof(double)), *mnr=calloc(P,sizeof(double)), *mxr=calloc(P,sizeof(double)), *minv=calloc(P,sizeof(double));
  double *R=malloc(N*sizeof(double)); Vout=R;
  if (argc>4 && !strcmp(argv[4],"apply")){ Vin=v; applyT_full();
    FILE *of=fopen(argv[5],"wb"); fwrite(R,sizeof(double),N,of); fclose(of); return 0; }
  if (certify){
    fesetround(FE_UPWARD);
    /* rounding mode is per thread: set it in every OpenMP worker too */
    #pragma omp parallel
    { fesetround(FE_UPWARD); }
    Vin=v; size_t peak=applyT_full();
    for(int p=0;p<P;p++){mxr[p]=0; minv[p]=INFINITY;}
    for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i);
      if (!(v[i]>0)){ fprintf(stderr,"nonpositive v at %zu\n",i); return 4; }
      double r = R[i]/v[i]; if (r>mxr[p]) mxr[p]=r; if (v[i]<minv[p]) minv[p]=v[i]; }
    #pragma omp parallel
    { fesetround(FE_TONEAREST); }
    fesetround(FE_TONEAREST);
    printf("peak %zu\n",peak);
    for(int p=0;p<P;p++) printf("CERT p=%d maxratio_up=%.17g minv=%.3g\n",p,mxr[p],minv[p]);
    return 0;
  }
  for (int it=0; it<iters; it++){
    Vin=v; size_t peak=applyT_full();
    for(int p=0;p<P;p++){mx[p]=0; mnr[p]=INFINITY; mxr[p]=0;}
    for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i); double r=R[i]/v[i];
      if(r<mnr[p])mnr[p]=r; if(r>mxr[p])mxr[p]=r; if(R[i]>mx[p])mx[p]=R[i]; }
    /* damped step v <- Tv + lam_p v (lam_p = midpoint ratio) to kill -rho oscillation */
    { double *lam=calloc(P,sizeof(double)), *mm=calloc(P,sizeof(double));
      for(int p=0;p<P;p++) lam[p]=0.5*(mnr[p]+mxr[p]);
      for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i); R[i]+=lam[p]*v[i]; if(R[i]>mm[p])mm[p]=R[i]; }
      for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i); double x=R[i]/mm[p]; v[i]= x>1e-300?x:1e-300; }
      free(lam); free(mm); }
    if (it%10==9 || it==iters-1){
      double best=0; int bp=0; for(int p=0;p<P;p++) if(mxr[p]>best){best=mxr[p];bp=p;}
      printf("it %d peak %zu  best p=%d  [%.15g, %.15g]  W<=%.12g\n",it+1,peak,bp,mnr[bp],mxr[bp],pow(mxr[bp],1.0/n));
      fflush(stdout);
    }
  }
  vf=fopen(argv[3],"wb"); fwrite(v,sizeof(double),N,vf); fclose(vf);
  for(int p=0;p<P;p++) printf("sector %d  [%.15g, %.15g]\n",p,mnr[p],mxr[p]);
  return 0;
}
