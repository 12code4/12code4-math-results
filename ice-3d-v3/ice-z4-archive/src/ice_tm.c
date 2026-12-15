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

typedef struct { int k; int lo, r; } Reg;

static inline void range_of(int k, int *lo, int *r){
  int rem = D - k; int l = D/2 - rem; if (l < 0) l = 0;
  int h = k + 1; if (h > D/2 + 1) h = D/2 + 1;
  *lo = l; *r = h - l + 1;
}

/* apply T to A (size 2^n), result in A; uses B as scratch. returns peak size */
static size_t applyT(void){
  Reg reg[64]; size_t sz = (size_t)1 << n, peak = sz;
  for (int s=0;s<n;s++){ reg[s].k=0; range_of(0,&reg[s].lo,&reg[s].r); }
  /* register s has stride prod_{t>s} r_t  (site n-1 least significant) */
  for (int e=0;e<m;e++){
    int u=eu[e], v=ev[e]; int p = u<v?u:v, q = u<v?v:u;
    Reg ou=reg[u], ov=reg[v], nu=ou, nv=ov;
    nu.k++; nv.k++; range_of(nu.k,&nu.lo,&nu.r); range_of(nv.k,&nv.lo,&nv.r);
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
  for (int s=0;s<n;s++){ if (reg[s].k!=D || reg[s].lo!=D/2 || reg[s].r!=2){fprintf(stderr,"site %d degree %d != D\n",s,reg[s].k); exit(3);} }
  return peak;
}

int main(int argc, char **argv){
  if (argc<4){ fprintf(stderr,"usage\n"); return 1; }
  FILE *f=fopen(argv[1],"r"); if(!f){perror("graph");return 1;}
  if (fscanf(f,"%d %d %d",&n,&D,&m)!=3) return 1;
  eu=malloc(m*sizeof(int)); ev=malloc(m*sizeof(int));
  for(int e=0;e<m;e++) if(fscanf(f,"%d %d",&eu[e],&ev[e])!=2) return 1;
  fclose(f);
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
  if (argc>4 && !strcmp(argv[4],"apply")){ memcpy(A,v,N*sizeof(double)); applyT();
    FILE *of=fopen(argv[5],"wb"); fwrite(A,sizeof(double),N,of); fclose(of); return 0; }
  if (certify){
    fesetround(FE_UPWARD);
    /* rounding mode is per thread: set it in every OpenMP worker too */
    #pragma omp parallel
    { fesetround(FE_UPWARD); }
    memcpy(A,v,N*sizeof(double));
    size_t peak=applyT();
    for(int p=0;p<P;p++){mxr[p]=0; minv[p]=INFINITY;}
    for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i);
      if (!(v[i]>0)){ fprintf(stderr,"nonpositive v at %zu\n",i); return 4; }
      double r = A[i]/v[i]; if (r>mxr[p]) mxr[p]=r; if (v[i]<minv[p]) minv[p]=v[i]; }
    #pragma omp parallel
    { fesetround(FE_TONEAREST); }
    fesetround(FE_TONEAREST);
    printf("peak %zu\n",peak);
    for(int p=0;p<P;p++) printf("CERT p=%d maxratio_up=%.17g minv=%.3g\n",p,mxr[p],minv[p]);
    return 0;
  }
  for (int it=0; it<iters; it++){
    memcpy(A,v,N*sizeof(double));
    size_t peak=applyT();
    for(int p=0;p<P;p++){mx[p]=0; mnr[p]=INFINITY; mxr[p]=0;}
    for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i); double r=A[i]/v[i];
      if(r<mnr[p])mnr[p]=r; if(r>mxr[p])mxr[p]=r; if(A[i]>mx[p])mx[p]=A[i]; }
    /* damped step v <- Tv + lam_p v (lam_p = midpoint ratio) to kill -rho oscillation */
    { double *lam=calloc(P,sizeof(double)), *mm=calloc(P,sizeof(double));
      for(int p=0;p<P;p++) lam[p]=0.5*(mnr[p]+mxr[p]);
      for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i); A[i]+=lam[p]*v[i]; if(A[i]>mm[p])mm[p]=A[i]; }
      for(size_t i=0;i<N;i++){ int p=__builtin_popcountll(i); double x=A[i]/mm[p]; v[i]= x>1e-300?x:1e-300; }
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
