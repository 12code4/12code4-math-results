/* diagtube.c — upper bounds for the Z^3 hard-square entropy kappa_3 via the
   diagonal-layer tube (layers x-y = const).

   Tube: Z^3 modulo the periods (a,a,0) and (0,0,B) (B = 2b even), infinite along (1,-1,0).
   In u = x+y, v = x-y coordinates the layer v = const has the sites (u,z) with u = v (mod 2),
   u mod 2a, z mod B: a "lines" (fixed u), each a z-cycle C_B. No edges inside a layer except
   along z. E-layer line i (u = 2i) touches O-layer lines i (u = 2i+1) and i-1 (u = 2i-1)
   at the same z.  M(s,t) = 1 iff the E-state s and the O-state t are compatible.
   Theorem (journal): kappa_3^(2N) <= lambda(M M^T) = sigma_max(M)^2, N = a*B.

   This program: power iteration for lambda(M M^T) in float32, then (option -c) a
   Collatz-Wielandt pass with every addition rounded upward (fesetround(FE_UPWARD) in every
   thread), giving a rigorous upper bound  lambda <= max_s (A v)_s / v_s.

   Data layout: a state is a tuple of a line masks (B bits); the operator is applied one
   z-slice at a time ("mixed" states: bits < k are output bits, bits >= k input bits).
   Build: gcc -O2 -fopenmp -frounding-math -o diagtube diagtube.c -lm
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

static int A_, B_;
static int pathok(unsigned m,int lo,int hi){ /* bits outside [lo,hi) zero, no two adjacent */
  for(int z=0;z<B_;z++) if(((m>>z)&1) && (z<lo||z>=hi)) return 0;
  for(int z=lo;z+1<hi;z++) if(((m>>z)&1)&&((m>>(z+1))&1)) return 0;
  return 1;
}
/* per stage k (0..B): DP_k = path-valid masks on [0,k) ; CP_k = path-valid masks on [k,B)
   line state at stage k = (dp,cp), rank = rd*|CP_k| + rc.  Stage B additionally cyclic-valid
   (enforced when the last bit is written).  Stage 0 holds cyclic-valid inputs only. */
static int nD[64], nC[64];
static unsigned *Dl[64], *Cl[64];
static int *Drank[64], *Crank[64];
static void build_lists(void){
  int full=1<<B_;
  for(int k=0;k<=B_;k++){
    Dl[k]=malloc(sizeof(unsigned)*full); Cl[k]=malloc(sizeof(unsigned)*full);
    Drank[k]=malloc(sizeof(int)*full); Crank[k]=malloc(sizeof(int)*full);
    nD[k]=nC[k]=0;
    for(int m=0;m<full;m++){ Drank[k][m]=-1; Crank[k][m]=-1; }
    for(int m=0;m<full;m++){ if(pathok(m,0,k)){ Drank[k][m]=nD[k]; Dl[k][nD[k]++]=m; }
                             if(pathok(m,k,B_)){ Crank[k][m]=nC[k]; Cl[k][nC[k]++]=m; } }
  }
}
static int64_t ipow(int64_t b,int e){ int64_t r=1; while(e--) r*=b; return r; }
/* stage size per line */
static int64_t mline(int k){ return (int64_t)nD[k]*nC[k]; }

/* one slice step k -> k+1 ; dir=0: N(d)=d|rot(d) (input E, output O: E line i ~ O lines i,i-1
   means O line j ~ E lines j, j+1, i.e. output bit j kills input bits j and j+1);
   we define it from the input's view: input line i must avoid output lines i and i-1.
   For output slice d (a bits over output lines), the killed input lines are d | rotl(d) where
   rotl moves output line j to input line j+1.  dir=1 (input O, output E): input line j must
   avoid output lines j and j+1: killed = d | rotr(d). */
static inline unsigned killed(unsigned d,int dir){
  unsigned mask=(1u<<A_)-1;
  if(dir==0) return (d | (d<<1) | (d>>(A_-1))) & mask;
  else       return (d | (d>>1) | (d<<(A_-1))) & mask;
}
typedef struct { int32_t c0,c1,d0,d1; } gent;
static void step(const float *in, float *out, int k, int dir){
  int a=A_;
  int64_t min_=mline(k), mout=mline(k+1);
  /* per-line group digits: (dp in DP_k, cr in CP_{k+1}) */
  int G=nD[k]*nC[k+1];
  gent *ge=malloc(sizeof(gent)*G);
  for(int gd=0;gd<G;gd++){
    unsigned dp=Dl[k][gd / nC[k+1]], cr=Cl[k+1][gd % nC[k+1]];
    int rd=Drank[k][dp];
    int rc0=Crank[k][cr], rc1=Crank[k][cr|(1u<<k)];
    ge[gd].c0 = rc0>=0? (int32_t)(rd*nC[k]+rc0) : -1;
    ge[gd].c1 = rc1>=0? (int32_t)(rd*nC[k]+rc1) : -1;
    unsigned dp1=dp|(1u<<k);
    int okd1 = Drank[k+1][dp1]>=0;
    if(k==B_-1 && (dp1&1u)) okd1=0;          /* cyclic closure of the output */
    int rcr=Crank[k+1][cr];
    ge[gd].d0 = (int32_t)(Drank[k+1][dp]*nC[k+1]+rcr);
    ge[gd].d1 = okd1? (int32_t)(Drank[k+1][dp1]*nC[k+1]+rcr) : -1;
  }
  int64_t pin[16], pout[16]; for(int i=0;i<a;i++){ pin[i]=ipow(min_,i); pout[i]=ipow(mout,i); }
  int64_t ngroups=ipow(G,a);
  unsigned S=1u<<a;
  /* parallel over the top digit */
  #pragma omp parallel
  {
    float f[64]; int64_t inoff[64], outoff[64];
    int dig[16];
    #pragma omp for schedule(dynamic,1)
    for(int top=0; top<G; top++){
      int64_t per=ngroups/G;
      for(int i=0;i<a;i++) dig[i]=0;
      dig[a-1]=top;
      for(int64_t g=0; g<per; g++){
        /* allowed masks and base offsets */
        unsigned allowC=0, allowD=0;
        int64_t bin=0, bout=0;
        for(int i=0;i<a;i++){ const gent *e=&ge[dig[i]];
          if(e->c0>=0) bin+=e->c0*pin[i]; /* c0 always valid when group exists? see below */
          if(e->c1>=0) allowC|=1u<<i;
          bout+=e->d0*pout[i];
          if(e->d1>=0) allowD|=1u<<i; }
        /* c0 can be -1 only if dp,cr themselves invalid — never (cr in CP_{k+1}). */
        inoff[0]=bin; f[0]=in[bin];
        for(unsigned c=1;c<S;c++){
          if(c & ~allowC){ f[c]=0.0f; continue; }
          int low=__builtin_ctz(c); unsigned prev=c&(c-1);
          const gent *e=&ge[dig[low]];
          inoff[c]=inoff[prev]+(int64_t)(e->c1-e->c0)*pin[low];
          f[c]=in[inoff[c]];
        }
        /* subset zeta over allowC */
        for(int j=0;j<a;j++) if(allowC>>j&1)
          for(unsigned c=0;c<S;c++) if((c>>j&1) && !(c&~allowC)) f[c]+=f[c^(1u<<j)];
        outoff[0]=bout;
        out[bout]=f[allowC & ~killed(0,dir)];
        for(unsigned d=1;d<S;d++){
          if(d & ~allowD) continue;
          int low=__builtin_ctz(d); unsigned prev=d&(d-1);
          const gent *e=&ge[dig[low]];
          outoff[d]=outoff[prev]+(int64_t)(e->d1-e->d0)*pout[low];
          out[outoff[d]]=f[allowC & ~killed(d,dir)];
        }
        /* odometer over digits 0..a-2 */
        for(int i=0;i<a-1;i++){ if(++dig[i]<G) break; dig[i]=0; }
      }
    }
  }
  free(ge);
}
/* compact cyclic index <-> stage-0 / stage-B index */
static int nCyc; static unsigned *cycl; static int *cycrank;
static int64_t ncomp;
static int32_t *c2s0, *c2sB;   /* per line: cyclic rank -> stage-0 line rank, stage-B line rank */
static void build_compact(void){
  int full=1<<B_; cycl=malloc(sizeof(unsigned)*full); cycrank=malloc(sizeof(int)*full); nCyc=0;
  for(int m=0;m<full;m++){ cycrank[m]=-1; if(pathok(m,0,B_) && !((m&1)&&((m>>(B_-1))&1))){cycrank[m]=nCyc; cycl[nCyc++]=m;} }
  c2s0=malloc(sizeof(int32_t)*nCyc); c2sB=malloc(sizeof(int32_t)*nCyc);
  for(int r=0;r<nCyc;r++){ unsigned m=cycl[r];
    c2s0[r]=Drank[0][0]*nC[0]+Crank[0][m];       /* stage 0: dp empty */
    c2sB[r]=Drank[B_][m]*nC[B_]+Crank[B_][0]; }  /* stage B: cp empty */
  ncomp=ipow(nCyc,A_);
}
static void scatter_compact(const float *x, float *st, int k){ /* compact -> stage k (0 or B) full array */
  int64_t m=mline(k), tot=ipow(m,A_);
  #pragma omp parallel for
  for(int64_t i=0;i<tot;i++) st[i]=0.0f;
  int32_t *map = (k==0)? c2s0 : c2sB;
  #pragma omp parallel for
  for(int64_t j=0;j<ncomp;j++){ int64_t r=j, off=0, p=1;
    for(int i=0;i<A_;i++){ off+=map[r%nCyc]*p; r/=nCyc; p*=m; }
    st[off]=x[j]; }
}
static void gather_compact(const float *st, float *x, int k){
  int64_t m=mline(k); int32_t *map=(k==0)? c2s0 : c2sB;
  #pragma omp parallel for
  for(int64_t j=0;j<ncomp;j++){ int64_t r=j, off=0, p=1;
    for(int i=0;i<A_;i++){ off+=map[r%nCyc]*p; r/=nCyc; p*=m; }
    x[j]=st[off]; }
}
static float *bufE, *bufO;
/* y = Op(x): dir 0 = M^T (E -> O), dir 1 = M (O -> E). x,y compact. */
static void apply(const float *x, float *y, int dir){
  scatter_compact(x, bufE, 0);
  float *cur=bufE, *nxt=bufO;
  for(int k=0;k<B_;k++){ step(cur,nxt,k,dir); float *t=cur; cur=nxt; nxt=t; }
  gather_compact(cur, y, B_);
}
int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: diagtube a B [iters] [-c vecfile_in] [-s vecfile_out]\n"); return 1; }
  A_=atoi(argv[1]); B_=atoi(argv[2]); int iters= argc>3? atoi(argv[3]) : 200;
  const char *cert=NULL, *save=NULL, *load=NULL;
  for(int i=4;i<argc;i++){ if(!strcmp(argv[i],"-c")) cert=argv[++i]; else if(!strcmp(argv[i],"-s")) save=argv[++i]; else if(!strcmp(argv[i],"-l")) load=argv[++i]; }
  build_lists(); build_compact();
  int64_t maxE=0,maxO=0;
  for(int k=0;k<=B_;k++){ int64_t s=ipow(mline(k),A_); if(k%2==0){ if(s>maxE) maxE=s; } else { if(s>maxO) maxO=s; } }
  fprintf(stderr,"a=%d B=%d N=%d states=%lld (line states %d), buffers %.2f+%.2f GB\n",A_,B_,A_*B_,(long long)ncomp,nCyc,maxE*4e-9,maxO*4e-9);
  bufE=malloc(sizeof(float)*maxE); bufO=malloc(sizeof(float)*maxO);
  float *x=malloc(sizeof(float)*ncomp), *y=malloc(sizeof(float)*ncomp), *z=y; /* apply() consumes its input before writing output */
  if(!bufE||!bufO||!x||!y){ fprintf(stderr,"oom\n"); return 2; }
  int N=A_*B_;
  if(cert){
    FILE *fp=fopen(cert,"rb"); if(!fp||fread(x,sizeof(float),ncomp,fp)!=(size_t)ncomp){ fprintf(stderr,"bad vec\n"); return 3;} fclose(fp);
    double vmin=1e300; for(int64_t j=0;j<ncomp;j++){ if(!(x[j]>0.0f)){ fprintf(stderr,"nonpositive entry %lld\n",(long long)j); return 4;} if(x[j]<vmin) vmin=x[j]; }
    /* upward rounding in every thread */
    int okmode=1;
    #pragma omp parallel reduction(&&:okmode)
    { fesetround(FE_UPWARD); okmode = (fegetround()==FE_UPWARD); }
    fesetround(FE_UPWARD);
    if(!okmode){ fprintf(stderr,"rounding mode not set\n"); return 5; }
    apply(x,y,0); apply(y,z,1);
    #pragma omp parallel
    { fesetround(FE_UPWARD); }
    double rmax=0; int64_t arg=-1;
    for(int64_t j=0;j<ncomp;j++){ double r=(double)z[j]/(double)x[j]; if(r>rmax){rmax=r;arg=j;} }
    /* rmax computed with upward-rounded division: rigorous upper bound of lambda(MM^T) */
    fesetround(FE_TONEAREST);
    printf("CERT a=%d B=%d N=%d lambda_upper=%.17g argmax=%lld vmin=%g\n",A_,B_,N,rmax,(long long)arg,vmin);
    printf("kappa3_upper(approx, outward-rounded later)=%.12f\n", pow(rmax,1.0/(2*N)));
    return 0;
  }
  if(load){ FILE *fp=fopen(load,"rb"); if(!fp||fread(x,sizeof(float),ncomp,fp)!=(size_t)ncomp){fprintf(stderr,"bad load\n");return 3;} fclose(fp); }
  else for(int64_t j=0;j<ncomp;j++) x[j]=1.0f;
  double t0=omp_get_wtime();
  for(int it=0; it<iters; it++){
    apply(x,y,0); apply(y,z,1);
    double num=0,den=0,rmin=1e300,rmax=0;
    #pragma omp parallel for reduction(+:num,den) reduction(min:rmin) reduction(max:rmax)
    for(int64_t j=0;j<ncomp;j++){ double xv=x[j], zv=z[j]; num+=xv*zv; den+=xv*xv; if(xv>0){ double r=zv/xv; if(r<rmin) rmin=r; if(r>rmax) rmax=r; } }
    double lam=num/den, nz=0;
    #pragma omp parallel for reduction(+:nz)
    for(int64_t j=0;j<ncomp;j++) nz+=(double)z[j]*z[j];
    nz=sqrt(nz)/sqrt((double)ncomp);
    #pragma omp parallel for
    for(int64_t j=0;j<ncomp;j++) x[j]=(float)(z[j]/nz);
    fprintf(stderr,"it %d lam %.12g  rayleigh^(1/2N) %.10f  CW [%.10f, %.10f]  %.0fs\n",it,lam,pow(lam,1.0/(2*N)),pow(rmin,1.0/(2*N)),pow(rmax,1.0/(2*N)),omp_get_wtime()-t0);
    if(save && (it%10==9 || it==iters-1)){ FILE *fp=fopen(save,"wb"); fwrite(x,sizeof(float),ncomp,fp); fclose(fp); }
  }
  return 0;
}
