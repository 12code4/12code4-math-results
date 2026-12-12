/* Perron root of the free-strip column transfer matrix of the square lattice.
   States: proper q-colourings a of the path P_k. T(a,b) = prod_i [a_i != b_i].
   T v is computed by a sweep that replaces b_j by a_j one site at a time.
   Intermediate state at step j (j sites of a done): (a_1..a_j proper) x (b_{j+1}..b_k proper),
   encoded as prefix index * suffix count + suffix index, where a path of length m is encoded as
   first colour * (q-1)^(m-1) + base-(q-1) digits of (c_{i+1}-c_i mod q) - 1.
   Usage: sq_free q k iters  -> power iteration, then certified Collatz-Wielandt bracket
   with FE_DOWNWARD / FE_UPWARD set inside every OpenMP thread. Prints hex-exact bounds. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include <stdint.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

static int q, k;
static int64_t pw[64]; /* (q-1)^i */
static int64_t cnt(int m){ return m==0 ? 1 : (int64_t)q*pw[m-1]; }

/* decode/encode helpers for a path of length m with index idx */
static inline int first_col(int64_t idx, int m){ return (int)(idx / pw[m-1]); }
static inline int last_col(int64_t idx, int m){
  int c = (int)(idx / pw[m-1]); int64_t r = idx % pw[m-1];
  for(int i=m-2;i>=0;i--){ int d=(int)(r/pw[i]); r%=pw[i]; c=(c+d+1)%q; }
  return c;
}

/* one application y = T x, x and y indexed by proper colourings of P_k. buf: two work arrays of size q*q*(q-1)^(k-2) */
static void apply(const double *x, double *y, double *w0, double *w1, int mode){
  /* f_0 = x (prefix length 0, suffix length k) */
  const double *src = x; double *dst = w0;
  for(int j=1;j<=k;j++){
    int lp = j-1, ls = k-j+1;            /* lengths in src: prefix lp, suffix ls */
    int64_t np = cnt(lp), ns = cnt(ls);
    int64_t np2 = cnt(j), ns2 = cnt(k-j); /* dst */
    if(j==k) dst = y; else dst = (j%2)? w0 : w1;
    #pragma omp parallel
    {
      if(mode>0) fesetround(FE_UPWARD); else if(mode<0) fesetround(FE_DOWNWARD); else fesetround(FE_TONEAREST);
      #pragma omp for schedule(static)
      for(int64_t P2=0; P2<np2; P2++){
        /* P2 = prefix of length j: (prefix P of length j-1, a_j) */
        int64_t P; int aj, alast=-1;
        if(j==1){ P=0; aj=(int)P2; }
        else { P = P2/(q-1); int d=(int)(P2%(q-1)); alast=last_col(P,lp); aj=(alast+d+1)%q; }
        (void)alast;
        for(int64_t S2=0; S2<ns2; S2++){
          /* S2 = suffix starting at b_{j+1}, length k-j */
          double s=0.0;
          if(k-j==0){
            for(int bj=0;bj<q;bj++){ if(bj==aj) continue; s += src[P*ns + bj]; }
          } else {
            int bn = first_col(S2,k-j); int64_t rest = S2 % pw[k-j-1];
            for(int bj=0;bj<q;bj++){
              if(bj==aj || bj==bn) continue;
              int d = ((bn-bj)%q+q)%q - 1;
              int64_t Sidx = (int64_t)bj*pw[ls-1] + (int64_t)d*pw[ls-2] + rest;
              s += src[P*ns + Sidx];
            }
          }
          dst[P2*ns2 + S2] = s;
        }
      }
    }
    src = dst;
  }
}

int main(int argc,char**argv){
  q=atoi(argv[1]); k=atoi(argv[2]); int iters=atoi(argv[3]);
  pw[0]=1; for(int i=1;i<64;i++) pw[i]=pw[i-1]*(q-1);
  int64_t N=cnt(k), M=(int64_t)q*q*(k>=2?pw[k-2]:1); if(M<N) M=N;
  double *v=malloc(8*N),*y=malloc(8*N),*w0=malloc(8*M),*w1=malloc(8*M),*yl=malloc(8*N);
  if(!v||!y||!w0||!w1||!yl){fprintf(stderr,"oom\n");return 1;}
  for(int64_t i=0;i<N;i++) v[i]=1.0;
  double lam=0;
  for(int it=0;it<iters;it++){
    apply(v,y,w0,w1,0);
    double mx=0; for(int64_t i=0;i<N;i++) if(y[i]>mx) mx=y[i];
    lam=mx; for(int64_t i=0;i<N;i++) v[i]=y[i]/mx;
  }
  /* make v exactly representable & positive (already doubles); check positivity */
  double vmin=1e300; for(int64_t i=0;i<N;i++) if(v[i]<vmin) vmin=v[i];
  apply(v,y,w0,w1,+1);  /* rounded up */
  apply(v,yl,w0,w1,-1); /* rounded down */
  fesetround(FE_UPWARD); double hi=0; for(int64_t i=0;i<N;i++){ double r=y[i]/v[i]; if(r>hi) hi=r; }
  fesetround(FE_DOWNWARD); double lo=1e300; for(int64_t i=0;i<N;i++){ double r=yl[i]/v[i]; if(r<lo) lo=r; }
  fesetround(FE_TONEAREST);
  int okdir=1; for(int64_t i=0;i<N;i++) if(y[i]<yl[i]) {okdir=0;break;}
  printf("q=%d k=%d states=%lld iters=%d vmin=%.3e power=%.15g\n",q,k,(long long)N,iters,vmin,lam);
  printf("CW lo=%a hi=%a  (%.17g %.17g) relwidth=%.2e rounding_ok=%d\n",lo,hi,lo,hi,(hi-lo)/hi,okdir);
  return 0;
}
