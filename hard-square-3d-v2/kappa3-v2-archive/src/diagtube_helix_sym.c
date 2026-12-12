/* diagtube_helix_sym.c (2026-12-07) — diagtube_helix.c with line-rotation symmetry compression:
   every array (vectors and mixed stages) is stored only on tuples whose line-0 digit is a maximal digit
   (one or more representatives per rotation orbit; all representatives are written).  The operator
   commutes with the rotation line i -> i+1 (killed() is rotation-equivariant, the helical closure
   i -> i+c too), so iterates started from an invariant vector stay invariant.
   ---- header of diagtube_helix.c ----
   diagtube_helix.c — diagtube.c generalized to the helical tube (2026-12-07).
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
static int64_t mline(int k){ return (int64_t)nD[k]*nC[k]; }
static int64_t *OFF[64];   /* OFF[k][v] = number of stored tuples with max digit < v */
static int64_t PW[1024][16];
static int64_t SZ[64];
static void build_off(void){
  for(int k=0;k<=B_;k++){ int m=(int)mline(k); OFF[k]=malloc(sizeof(int64_t)*(m+1)); OFF[k][0]=0;
    for(int v=0;v<m;v++) OFF[k][v+1]=OFF[k][v]+ipow(v+1,A_-1); SZ[k]=OFF[k][m]; }
  for(int v=0;v<1024;v++){ PW[v][0]=1; for(int i=1;i<16;i++) PW[v][i]=PW[v][i-1]*(v+1); }
}
/* index of the representative of tuple s with the max digit rotated to position p */
static inline int64_t idx_at(const int *s,int p,int M,int k){
  int64_t r=OFF[k][M]; const int64_t *pw=PW[M];
  for(int i=1;i<A_;i++){ int q=p+i; if(q>=A_) q-=A_; r+=s[q]*pw[i-1]; }
  return r;
}
static inline int64_t canon(const int *s,int k){
  int M=s[0],p=0; for(int i=1;i<A_;i++) if(s[i]>M){M=s[i];p=i;}
  return idx_at(s,p,M,k);
}
static inline unsigned killed(unsigned d,int dir){
  unsigned mask=(1u<<A_)-1;
  if(dir==0) return (d | (d<<1) | (d>>(A_-1))) & mask;
  else       return (d | (d>>1) | (d<<(A_-1))) & mask;
}
typedef struct { int32_t c0,c1,d0,d1; } gent;
static void step(const float *in, float *out, int k, int dir){
  int a=A_;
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
    int rcr=Crank[k+1][cr];
    ge[gd].d0 = (int32_t)(Drank[k+1][dp]*nC[k+1]+rcr);
    ge[gd].d1 = okd1? (int32_t)(Drank[k+1][dp1]*nC[k+1]+rcr) : -1;
  }
  int last=(k==B_-1);
  unsigned S=1u<<a;
  #pragma omp parallel
  {
    if(certmode) fesetround(FE_UPWARD);
    float f[256]; int dig[16], s[16];
    #pragma omp for schedule(dynamic,1)
    for(int top=G-1; top>=0; top--){
      int64_t per=ipow(top+1,a-1);
      dig[0]=top; for(int i=1;i<a;i++) dig[i]=0;
      for(int64_t g=0; g<per; g++){
        unsigned allowC=0, allowD=0, forb=0;
        for(int i=0;i<a;i++){ const gent *e=&ge[dig[i]]; if(e->c1>=0) allowC|=1u<<i; if(e->d1>=0) allowD|=1u<<i; }
        if(last){ for(int i=0;i<a;i++){ unsigned dp=Dl[k][dig[i] / nC[k+1]]; if(dp&1u) forb|=1u<<(((i-C_)%a+a)%a); } }
        for(unsigned c=0;c<S;c++){
          if(c & ~allowC){ f[c]=0.0f; continue; }
          for(int i=0;i<a;i++){ const gent *e=&ge[dig[i]]; s[i]= (c>>i&1)? e->c1 : e->c0; }
          f[c]=in[canon(s,k)];
        }
        for(int j=0;j<a;j++) if(allowC>>j&1)
          for(unsigned c=0;c<S;c++) if((c>>j&1) && !(c&~allowC)) f[c]+=f[c^(1u<<j)];
        for(unsigned d=0;d<S;d++){
          if(d & ~allowD) continue;
          for(int i=0;i<a;i++){ const gent *e=&ge[dig[i]]; s[i]= (d>>i&1)? e->d1 : e->d0; }
          float val= (d & forb)? 0.0f : f[allowC & ~killed(d,dir)];
          int M=s[0]; for(int i=1;i<a;i++) if(s[i]>M) M=s[i];
          for(int p=0;p<a;p++) if(s[p]==M) out[idx_at(s,p,M,k+1)]=val;
        }
        for(int i=1;i<a;i++){ if(++dig[i]<=top) break; dig[i]=0; }
      }
    }
  }
  free(ge);
}
static int64_t ncomp; static int nP;
static float *bufE, *bufO;
static void apply(int dir){
  float *cur=bufE, *nxt=bufO;
  for(int k=0;k<B_;k++){ step(cur,nxt,k,dir); float *t=cur; cur=nxt; nxt=t; }
  if(cur!=bufE){ fprintf(stderr,"layout error\n"); exit(9); }
}
/* validity and multiplicity of the stored tuples of stage 0 (= stage B), in storage order */
static char *ok; static unsigned char *mult;
static void build_ok(void){
  ok=malloc(ncomp); mult=malloc(ncomp);
  #pragma omp parallel for schedule(dynamic,1)
  for(int v=0; v<nP; v++){
    int s[16]; s[0]=v; for(int i=1;i<A_;i++) s[i]=0;
    int64_t base=OFF[0][v], per=ipow(v+1,A_-1);
    for(int64_t g=0; g<per; g++){
      unsigned m[16]; for(int i=0;i<A_;i++) m[i]=Cl[0][s[i]];
      int good=1; for(int i=0;i<A_;i++) if(((m[i]>>(B_-1))&1u) && (m[(i+C_)%A_]&1u)) good=0;
      /* orbit size / number of stored representatives: used only for weighted norms */
      int reps=0; for(int i=0;i<A_;i++) if(s[i]==v) reps++;
      /* period of the tuple under rotation */
      int per_r=A_; for(int t=1;t<A_;t++){ if(A_%t) continue; int same=1; for(int i=0;i<A_;i++) if(s[i]!=s[(i+t)%A_]){same=0;break;} if(same){per_r=t;break;} }
      ok[base+g]=good;
      /* each stored rep stands for per_r/reps*... tuples: orbit has per_r tuples, reps of which are stored with max at 0 counted with rotation multiplicity reps*per_r/A_ */
      mult[base+g]=(unsigned char)per_r; (void)reps;
      for(int i=1;i<A_;i++){ if(++s[i]<=v) break; s[i]=0; }
    }
  }
}
/* referee F3 (2026-12-07): the certificate is only valid for a rotation-invariant vector, so check that
   every stored representative of an orbit carries the same value (exact float equality). */
static int64_t orbit_mismatches(const float *x){
  int64_t bad=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:bad)
  for(int v=0; v<nP; v++){
    int s[16]; s[0]=v; for(int i=1;i<A_;i++) s[i]=0;
    int64_t base=OFF[0][v], per=ipow(v+1,A_-1);
    for(int64_t g=0; g<per; g++){
      for(int p=1;p<A_;p++) if(s[p]==v && x[idx_at(s,p,v,0)]!=x[base+g]) bad++;
      for(int i=1;i<A_;i++){ if(++s[i]<=v) break; s[i]=0; }
    }
  }
  return bad;
}
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: diagtube_helix_sym a B c [iters] [-c vec] [-s out] [-l in]\n"); return 1; }
  A_=atoi(argv[1]); B_=atoi(argv[2]); C_=atoi(argv[3]); int iters= argc>4? atoi(argv[4]) : 200;
  if(B_%2){ fprintf(stderr,"B must be even\n"); return 1; }
  C_=((C_%A_)+A_)%A_;
  const char *cert=NULL, *save=NULL, *load=NULL;
  for(int i=5;i<argc;i++){ if(!strcmp(argv[i],"-c")) cert=argv[++i]; else if(!strcmp(argv[i],"-s")) save=argv[++i]; else if(!strcmp(argv[i],"-l")) load=argv[++i]; }
  build_lists(); build_off();
  nP=nC[0]; if(nD[B_]!=nP){ fprintf(stderr,"layout mismatch\n"); return 1; }
  ncomp=SZ[0];
  int64_t maxE=0,maxO=0;
  for(int k=0;k<=B_;k++){ if(k%2==0){ if(SZ[k]>maxE) maxE=SZ[k]; } else { if(SZ[k]>maxO) maxO=SZ[k]; } }
  bufE=malloc(sizeof(float)*maxE); bufO=malloc(sizeof(float)*maxO);
  float *x=malloc(sizeof(float)*ncomp);
  if(!bufE||!bufO||!x){ fprintf(stderr,"oom\n"); return 2; }
  build_ok();
  int64_t nst=0; for(int64_t j=0;j<ncomp;j++) nst+=ok[j];
  int N=A_*B_;
  fprintf(stderr,"[sym] a=%d B=%d c=%d N=%d stored valid=%lld stored=%lld (full %lld), buffers %.2f+%.2f GB\n",A_,B_,C_,N,(long long)nst,(long long)ncomp,(long long)ipow(nP,A_),maxE*4e-9,maxO*4e-9);
  float *z=bufE;
  if(cert){
    FILE *fp=fopen(cert,"rb"); if(!fp||fread(x,sizeof(float),ncomp,fp)!=(size_t)ncomp){ fprintf(stderr,"bad vec\n"); return 3;} fclose(fp);
    double vmin=1e300;
    for(int64_t j=0;j<ncomp;j++){ if(ok[j]){ if(!(x[j]>0.0f)){ fprintf(stderr,"nonpositive entry %lld\n",(long long)j); return 4;} if(x[j]<vmin) vmin=x[j]; } else x[j]=0.0f; }
    { int64_t om=orbit_mismatches(x); fprintf(stderr,"orbit check: %lld mismatches\n",(long long)om);
      if(om){ fprintf(stderr,"vector is not rotation-invariant; refusing to certify\n"); return 7; } }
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
    printf("CERT[sym] a=%d B=%d c=%d N=%d lambda_upper=%.17g argmax=%lld vmin=%g\n",A_,B_,C_,N,rmax,(long long)arg,vmin);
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
    /* weights: a stored tuple of rotation period p with r stored reps represents p tuples over r reps;
       for the Rayleigh quotient use weight p/(#reps) -- here approximated by weight 1 on stored entries
       (CW bracket is exact regardless; Rayleigh shown for monitoring only) */
    double num=0,den=0,rmin=1e300,rmax=0,nz=0; int64_t cnt=0;
    #pragma omp parallel for reduction(+:num,den,nz,cnt) reduction(min:rmin) reduction(max:rmax)
    for(int64_t j=0;j<ncomp;j++){ if(!ok[j]) continue; double xv=x[j], zv=z[j]; num+=xv*zv; den+=xv*xv; nz+=zv*zv; cnt++; if(xv>0){ double r=zv/xv; if(r<rmin) rmin=r; if(r>rmax) rmax=r; } }
    double lam=num/den;
    nz=sqrt(nz)/sqrt((double)cnt);
    #pragma omp parallel for
    for(int64_t j=0;j<ncomp;j++) x[j]= ok[j]? (float)(z[j]/nz) : 0.0f;
    fprintf(stderr,"it %d lam~ %.12g  CW [%.10f, %.10f]  %.0fs\n",it,lam,pow(rmin,1.0/(2*N)),pow(rmax,1.0/(2*N)),omp_get_wtime()-t0);
    if(save && (it%3==2 || it==iters-1)){ FILE *fp=fopen(save,"wb"); fwrite(x,sizeof(float),ncomp,fp); fclose(fp); }
  }
  return 0;
}
