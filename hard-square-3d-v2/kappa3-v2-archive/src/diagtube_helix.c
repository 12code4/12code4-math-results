/* diagtube_helix.c — diagtube.c generalized to the helical tube (2026-12-07).
   Tube: Z^3 modulo (a,a,0) and (-c,-c,B), B even, infinite along (1,-1,0).  The layer graph is
   a lines of length B whose z-ends are joined with a shift: site (line i, z=B-1) is adjacent to
   (line (i+c) mod a, z=0)  [(i,i,B) = (i+c,i+c,0) mod Gamma].  c = 0 is the tube of diagtube.c.  Vectors are stored on all
   per-line path-valid tuples (stage-0 layout = stage-B layout); entries of tuples that break a
   helical wrap condition are kept at 0.
   Usage: diagtube_helix a B c [iters] [-s out] [-l in] [-c cert]
   ---- original header of diagtube.c follows ----
   diagtube.c — upper bounds for the Z^3 hard-square entropy kappa_3 via the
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

static int A_, B_, C_; static int certmode=0;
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
    int okd1 = Drank[k+1][dp1]>=0;            /* helical closure handled per group below */
    int rcr=Crank[k+1][cr];
    ge[gd].d0 = (int32_t)(Drank[k+1][dp]*nC[k+1]+rcr);
    ge[gd].d1 = okd1? (int32_t)(Drank[k+1][dp1]*nC[k+1]+rcr) : -1;
  }
  int64_t pin[16], pout[16]; for(int i=0;i<a;i++){ pin[i]=ipow(min_,i); pout[i]=ipow(mout,i); }
  int64_t ngroups=ipow(G,a);
  unsigned S=1u<<a;
  /* parallel over the top digit */
  int last = (k==B_-1);
  #pragma omp parallel
  {
    if(certmode) fesetround(FE_UPWARD);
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
        unsigned forb=0;   /* last step: output line i bit B-1 forbidden if line (i+c)%a bit 0 set */
        if(last){ for(int i=0;i<a;i++){ unsigned dp=Dl[k][dig[i] / nC[k+1]]; if(dp&1u) forb|=1u<<(((i-C_)%a+a)%a); } }
        outoff[0]=bout;
        out[bout]=f[allowC & ~killed(0,dir)];
        for(unsigned d=1;d<S;d++){
          if(d & ~allowD) continue;
          int low=__builtin_ctz(d); unsigned prev=d&(d-1);
          const gent *e=&ge[dig[low]];
          outoff[d]=outoff[prev]+(int64_t)(e->d1-e->d0)*pout[low];
          out[outoff[d]]= (d & forb)? 0.0f : f[allowC & ~killed(d,dir)];
        }
        /* odometer over digits 0..a-2 */
        for(int i=0;i<a-1;i++){ if(++dig[i]<G) break; dig[i]=0; }
      }
    }
  }
  free(ge);
}

/* vector layout: stage 0 (= stage B) array, per-line rank = rank of the path-valid mask */
static int64_t ncomp; static int nP;
static float *bufE, *bufO;
static int validx(int64_t j){ /* helical wrap condition for the tuple of index j */
  unsigned m[16]; for(int i=0;i<A_;i++){ m[i]=Cl[0][j%nP]; j/=nP; }
  for(int i=0;i<A_;i++) if(((m[i]>>(B_-1))&1u) && (m[(i+C_)%A_]&1u)) return 0;
  return 1;
}
/* in place on bufE: stage 0 -> stage B (B even, so the result is back in bufE) */
static void apply(int dir){
  float *cur=bufE, *nxt=bufO;
  for(int k=0;k<B_;k++){ step(cur,nxt,k,dir); float *t=cur; cur=nxt; nxt=t; }
  if(cur!=bufE){ fprintf(stderr,"layout error\n"); exit(9); }
}
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: diagtube_helix a B c [iters] [-c vecfile_in] [-s vecfile_out] [-l vecfile_in]\n"); return 1; }
  A_=atoi(argv[1]); B_=atoi(argv[2]); C_=atoi(argv[3]); int iters= argc>4? atoi(argv[4]) : 200;
  if(B_%2){ fprintf(stderr,"B must be even\n"); return 1; }
  C_=((C_%A_)+A_)%A_;
  const char *cert=NULL, *save=NULL, *load=NULL;
  for(int i=5;i<argc;i++){ if(!strcmp(argv[i],"-c")) cert=argv[++i]; else if(!strcmp(argv[i],"-s")) save=argv[++i]; else if(!strcmp(argv[i],"-l")) load=argv[++i]; }
  build_lists();
  nP=nC[0]; if(nD[B_]!=nP){ fprintf(stderr,"layout mismatch\n"); return 1; }
  ncomp=ipow(nP,A_);
  int64_t maxE=0,maxO=0;
  for(int k=0;k<=B_;k++){ int64_t s=ipow(mline(k),A_); if(k%2==0){ if(s>maxE) maxE=s; } else { if(s>maxO) maxO=s; } }
  bufE=malloc(sizeof(float)*maxE); bufO=malloc(sizeof(float)*maxO);
  float *x=malloc(sizeof(float)*ncomp);
  if(!bufE||!bufO||!x){ fprintf(stderr,"oom\n"); return 2; }
  char *ok=malloc(ncomp); int64_t nvalid=0;
  #pragma omp parallel for reduction(+:nvalid)
  for(int64_t j=0;j<ncomp;j++){ ok[j]=validx(j); nvalid+=ok[j]; }
  int N=A_*B_;
  fprintf(stderr,"a=%d B=%d c=%d N=%d valid states=%lld (layout %lld), buffers %.2f+%.2f GB\n",A_,B_,C_,N,(long long)nvalid,(long long)ncomp,maxE*4e-9,maxO*4e-9);
  float *z=bufE;
  if(cert){
    FILE *fp=fopen(cert,"rb"); if(!fp||fread(x,sizeof(float),ncomp,fp)!=(size_t)ncomp){ fprintf(stderr,"bad vec\n"); return 3;} fclose(fp);
    double vmin=1e300;
    for(int64_t j=0;j<ncomp;j++){ if(ok[j]){ if(!(x[j]>0.0f)){ fprintf(stderr,"nonpositive entry %lld\n",(long long)j); return 4;} if(x[j]<vmin) vmin=x[j]; } else x[j]=0.0f; }
    int okmode=1;
    #pragma omp parallel reduction(&&:okmode)
    { fesetround(FE_UPWARD); okmode = (fegetround()==FE_UPWARD); }
    fesetround(FE_UPWARD);
    if(!okmode){ fprintf(stderr,"rounding mode not set\n"); return 5; }
    certmode=1;
    memcpy(bufE,x,sizeof(float)*ncomp);
    apply(0); apply(1);
    double rmax=0; int64_t arg=-1, bad=0;
    for(int64_t j=0;j<ncomp;j++){ if(!ok[j]){ if(z[j]!=0.0f) bad++; continue; } double r=(double)z[j]/(double)x[j]; if(r>rmax){rmax=r;arg=j;} }
    fesetround(FE_TONEAREST);
    if(bad){ fprintf(stderr,"nonzero output on %lld invalid tuples\n",(long long)bad); return 6; }
    printf("CERT a=%d B=%d c=%d N=%d lambda_upper=%.17g argmax=%lld vmin=%g\n",A_,B_,C_,N,rmax,(long long)arg,vmin);
    printf("kappa3_upper(approx, outward-rounded later)=%.12f\n", pow(rmax,1.0/(2*N)));
    return 0;
  }
  if(load){ FILE *fp=fopen(load,"rb"); if(!fp||fread(x,sizeof(float),ncomp,fp)!=(size_t)ncomp){fprintf(stderr,"bad load\n");return 3;} fclose(fp); }
  else for(int64_t j=0;j<ncomp;j++) x[j]=1.0f;
  for(int64_t j=0;j<ncomp;j++) if(!ok[j]) x[j]=0.0f;
  double t0=omp_get_wtime();
  for(int it=0; it<iters; it++){
    memcpy(bufE,x,sizeof(float)*ncomp);
    apply(0); apply(1);
    double num=0,den=0,rmin=1e300,rmax=0,nz=0;
    #pragma omp parallel for reduction(+:num,den,nz) reduction(min:rmin) reduction(max:rmax)
    for(int64_t j=0;j<ncomp;j++){ if(!ok[j]) continue; double xv=x[j], zv=z[j]; num+=xv*zv; den+=xv*xv; nz+=zv*zv; if(xv>0){ double r=zv/xv; if(r<rmin) rmin=r; if(r>rmax) rmax=r; } }
    double lam=num/den;
    nz=sqrt(nz)/sqrt((double)nvalid);
    #pragma omp parallel for
    for(int64_t j=0;j<ncomp;j++) x[j]= ok[j]? (float)(z[j]/nz) : 0.0f;
    fprintf(stderr,"it %d lam %.12g  rayleigh^(1/2N) %.10f  CW [%.10f, %.10f]  %.0fs\n",it,lam,pow(lam,1.0/(2*N)),pow(rmin,1.0/(2*N)),pow(rmax,1.0/(2*N)),omp_get_wtime()-t0);
    if(save && (it%5==4 || it==iters-1)){ FILE *fp=fopen(save,"wb"); fwrite(x,sizeof(float),ncomp,fp); fclose(fp); }
  }
  return 0;
}
