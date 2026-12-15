/* Degree-weighted certificate for the pruned (kill-rule) walk automaton, independent check.
   Automaton construction copied from src/indep/autom.c (PT memory rule, rotation-lumped,
   L<R<S kills by u_1..u_{L-1}); everything after the build is new:
   CSR storage, out-degrees, power iteration on B = diag(P_deg/2^40) M (OpenMP),
   own integer vector x, and an exact 128-bit check of
       P_deg(i) * (Mx)_i * 2^20 <= (2^20 - 1) * 2^40 * x_i     for every state i.
   deg(root) = 4 uses P_4 := P_3 (as in the claim).
   Usage: autom_w K P1 P2 P3 [P4=P3]
   Build: gcc -O2 -fopenmp autom_w.c -o autom_w -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <xmmintrin.h>
#include <pmmintrin.h>
#include <omp.h>
typedef unsigned __int128 u128;
static const int DX[4]={1,0,-1,0}, DY[4]={0,1,0,-1};   /* E N W S */
static int K;
#define KEY(L,s) (((uint64_t)(L)<<56)|(s))
static uint64_t *hk; static uint32_t *hv; static uint64_t hmask;
static uint64_t *keys; static uint64_t nst, cap;
static uint64_t hsh(uint64_t x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static uint32_t getid(uint64_t key){
  uint64_t h=hsh(key)&hmask;
  while(hk[h]!=~0ULL){ if(hk[h]==key) return hv[h]; h=(h+1)&hmask; }
  if(nst==cap){cap*=2; keys=realloc(keys,cap*sizeof*keys); if(!keys){fprintf(stderr,"oom keys\n");exit(1);}}
  if(nst>=(hmask+1)*3/4){fprintf(stderr,"hash too full\n");exit(1);}
  hk[h]=key; hv[h]=(uint32_t)nst; keys[nst]=key; return (uint32_t)nst++;
}
static int rk(int in,int out){int d=(out-in)&3; return d==0?2:d==1?0:d==3?1:-1;}
static uint32_t *dst; static uint64_t ne, ecap; static uint32_t *rp;   /* CSR */
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

int main(int argc,char**argv){
  _mm_setcsr(_mm_getcsr()|0x8040);   /* FTZ+DAZ: float power iteration only */
  K=atoi(argv[1]); uint64_t P[5]; P[0]=0; P[1]=strtoull(argv[2],0,10); P[2]=strtoull(argv[3],0,10);
  P[3]=strtoull(argv[4],0,10); P[4]=argc>5?strtoull(argv[5],0,10):P[3];
  for(int d=1;d<=4;d++) if(P[d]>=(1ULL<<41)){fprintf(stderr,"P too large\n");return 1;}
  double t0=now();
  int hb = K<=20?22 : K<=22?23 : K<=24?25 : K<=26?28 : 30;
  hmask=(1ULL<<hb)-1;
  hk=malloc((hmask+1)*8); hv=malloc((hmask+1)*4); memset(hk,0xff,(hmask+1)*8);
  cap=1<<20; keys=malloc(cap*8); ecap=1<<22; dst=malloc(ecap*4);
  uint64_t rpcap=1<<20; rp=malloc(rpcap*4);
  getid(KEY(0,0));   /* state 0 = empty string (root) */
  int st[64], ux[64], uy[64];
  for(uint64_t q=0;q<nst;q++){
    if(q+2>rpcap){rpcap*=2; rp=realloc(rp,rpcap*4);}
    rp[q]=(uint32_t)ne;
    uint64_t key=keys[q]; int L=key>>56;
    for(int i=0;i<L;i++) st[i]=(key>>(2*i))&3;
    ux[0]=uy[0]=0; for(int i=0;i<L;i++){ux[i+1]=ux[i]+DX[st[i]];uy[i+1]=uy[i]+DY[st[i]];}
    for(int a=0;a<4;a++){
      int yx=ux[L]+DX[a], yy=uy[L]+DY[a], bad=0;
      for(int t=0;t<=L && !bad;t++) if(ux[t]==yx&&uy[t]==yy) bad=1;
      if(bad) continue;
      for(int t=1;t<=L-1 && !bad;t++){
        int dx=yx-ux[t], dy=yy-uy[t];
        if(abs(dx)+abs(dy)!=1) continue;
        int b = dx==1?0: dy==1?1: dx==-1?2:3;
        int r1=rk(st[t-1],st[t]), r2=rk(st[t-1],b);
        if(r1<0||r2<0){fprintf(stderr,"bug\n");exit(1);}
        if(r1<r2) bad=1;
      }
      if(bad) continue;
      int n=L+1; st[L]=a; int vx[64],vy[64]; memcpy(vx,ux,sizeof(int)*(L+1)); memcpy(vy,uy,sizeof(int)*(L+1)); vx[n]=yx; vy[n]=yy;
      int s0=0; while((n-s0)+abs(vx[s0]-vx[n])+abs(vy[s0]-vy[n])>K) s0++;
      int r=st[s0]; uint64_t bits=0;
      for(int i=s0;i<n;i++) bits|=(uint64_t)((st[i]-r)&3)<<(2*(i-s0));
      uint32_t d=getid(KEY(n-s0,bits));
      if(ne==ecap){ecap*=2; dst=realloc(dst,ecap*4); if(!dst){fprintf(stderr,"oom edges\n");exit(1);}}
      dst[ne++]=d;
    }
  }
  if(ne>=(1ULL<<32)){fprintf(stderr,"too many edges for u32 CSR\n");return 1;}
  rp[nst]=(uint32_t)ne;
  free(hk); free(hv); free(keys);
  uint32_t N=(uint32_t)nst;
  uint8_t *deg=malloc(N); uint64_t degcnt[5]={0,0,0,0,0}; int bad=0;
  for(uint32_t i=0;i<N;i++){ uint32_t d=rp[i+1]-rp[i]; if(d>4||(d==4&&i!=0)) bad=1; deg[i]=d; degcnt[d]++; }
  /* root never re-entered? */
  for(uint64_t e=0;e<ne;e++) if(dst[e]==0) bad|=2;
  double t1=now();
  printf("K=%d states=%u edges=%llu build=%.1fs  deg0..4: %llu %llu %llu %llu %llu  deg(root)=%d  anomalies=%d\n",
    K,N,(unsigned long long)ne,t1-t0,(unsigned long long)degcnt[0],(unsigned long long)degcnt[1],
    (unsigned long long)degcnt[2],(unsigned long long)degcnt[3],(unsigned long long)degcnt[4],deg[0],bad);
  fflush(stdout);
  double *v=malloc((size_t)N*8),*w=malloc((size_t)N*8);
  /* walk counts a_n = e0^T M^n 1, n<=16 (consistency with autom.c / brute.c) */
  { double *c=v,*c2=w; memset(c,0,(size_t)N*8); c[0]=1; printf("a_n:");
    for(int n=0;n<=16;n++){ double s=0; for(uint32_t i=0;i<N;i++) s+=c[i]; printf(" %.0f",s);
      memset(c2,0,(size_t)N*8); for(uint32_t i=0;i<N;i++) if(c[i]!=0) for(uint32_t e=rp[i];e<rp[i+1];e++) c2[dst[e]]+=c[i];
      double*t=c;c=c2;c2=t; }
    printf("\n"); fflush(stdout); }
  double wt[5]; for(int d=0;d<=4;d++) wt[d]=ldexp((double)P[d],-40);
  for(uint32_t i=0;i<N;i++) v[i]=1;
  double lo=0,hi=0; int it; const double SIG=0.5;
  for(it=0;it<100000;it++){
    double mx=0;
    #pragma omp parallel for schedule(static,65536) reduction(max:mx)
    for(uint32_t i=0;i<N;i++){ double s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=v[dst[e]]; s*=wt[deg[i]]; w[i]=s; if(s>mx) mx=s; }
    int chk=(it%20==19);
    if(chk){ double vmax=0; for(uint32_t i=0;i<N;i++) if(v[i]>vmax) vmax=v[i];
      double l2=1e300,h2=0, thr=vmax*1e-60;
      #pragma omp parallel for schedule(static,65536) reduction(min:l2) reduction(max:h2)
      for(uint32_t i=0;i<N;i++) if(v[i]>thr){ double r=w[i]/v[i]; if(r<l2) l2=r; if(r>h2) h2=r; }
      lo=l2; hi=h2; }
    #pragma omp parallel for schedule(static,65536)
    for(uint32_t i=0;i<N;i++) w[i]=(w[i]+SIG*v[i])/(mx+SIG);
    double*t=v;v=w;w=t;
    if(chk && it%2000==1999){ printf("  it %d bracket [%.12f, %.12f]\n",it+1,lo,hi); fflush(stdout); }
    if(chk && hi-lo<1e-11*hi) break;
  }
  double t2=now();
  printf("power: iters=%d rho bracket (v>1e-60 max) = [%.12f, %.12f] time=%.1fs\n",it+1,lo,hi,t2-t1); fflush(stdout);
  /* integer vector */
  uint64_t *x=malloc((size_t)N*8), *mxv=(uint64_t*)w;   /* reuse w's memory for Mx */
  double vmax=0; for(uint32_t i=0;i<N;i++) if(v[i]>vmax) vmax=v[i];
  for(uint32_t i=0;i<N;i++) x[i]=(uint64_t)floor(ldexp(v[i]/vmax,40))+1;
  double rhop=hi*(1+1e-9);
  const u128 RHSC=(((u128)1<<20)-1)<<40;
  int ref; uint64_t nfail=0;
  for(ref=0;ref<=200;ref++){
    #pragma omp parallel for schedule(static,65536)
    for(uint32_t i=0;i<N;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]]; mxv[i]=s; }
    uint64_t ch=0; nfail=0; double worst=0;
    #pragma omp parallel for schedule(static,65536) reduction(+:ch,nfail) reduction(max:worst)
    for(uint32_t i=0;i<N;i++){
      double r=wt[deg[i]]*(double)mxv[i]/(double)x[i]; if(r>worst) worst=r;
      if(((u128)P[deg[i]]*mxv[i])<<20 > RHSC*x[i]) nfail++;
      if(r>rhop){ uint64_t need=(uint64_t)ceil(wt[deg[i]]*(double)mxv[i]/rhop)+1; if(need>x[i]){x[i]=need;ch++;} }
    }
    printf("  refine %d: max ratio %.10f, exact failures %llu, raised %llu\n",ref,worst,(unsigned long long)nfail,(unsigned long long)ch); fflush(stdout);
    if(nfail==0 || ch==0) break;
  }
  /* final, independent exact pass */
  uint64_t xmax=0; for(uint32_t i=0;i<N;i++){ if(x[i]==0){printf("x zero\n");return 1;} if(x[i]>xmax) xmax=x[i]; }
  if(xmax>=(1ULL<<60)){printf("x too large for the 128-bit check\n");return 1;}
  for(uint32_t i=0;i<N;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]]; mxv[i]=s; }
  uint64_t fails=0; long double worst=0; uint32_t warg=0; long double worstnr=0;
  for(uint32_t i=0;i<N;i++){
    u128 lhs=((u128)P[deg[i]]*mxv[i])<<20, rhs=RHSC*x[i];
    if(lhs>rhs) fails++;
    long double r=(long double)P[deg[i]]*(long double)mxv[i]/((long double)x[i]*ldexpl(1.0L,40));
    if(r>worst){worst=r;warg=i;} if(i!=0 && r>worstnr) worstnr=r;
  }
  printf("CERT K=%d: %s  failures=%llu  max ratio=%.9Lf (state %u, deg %d)  max ratio excl. root=%.9Lf  xmax=2^%.2f  time=%.1fs total=%.1fs\n",
    K, fails?"FAIL":"PASS", (unsigned long long)fails, worst, warg, deg[warg], worstnr, log2((double)xmax), now()-t2, now()-t0);
  return fails?2:0;
}
