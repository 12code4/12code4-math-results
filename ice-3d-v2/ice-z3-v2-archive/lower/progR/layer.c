// Layer transfer operator for 3-in/3-out ice with dangling (free) boundaries.
// Grid: R rows (vertical direction, free or periodic), each row C sites (horizontal, free with dangling ends).
// Site s = j*C + i. State a,b in {0,1}^n, n=R*C. (Tv)(a) = sum_b T(a,b) v(b),
// T(a,b) = # in-plane orientations (incl. dangling edges) with in-plane in-degree 2 - a_s + b_s.
// Local rule at site: f_old + g_old + a = f_new + g_new + b  (f: vertical edge bit, 1 = points +vert; g: horizontal, 1 = points +horiz)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct { int R, C, vper; int n; double *st; } Layer;

static int pairs[20][2]; static int npairs = 0;
static void init_pairs(void){
  npairs=0;
  for(int nw=0;nw<8;nw++) for(int od=0;od<8;od++){
    int a=nw&1, fn=(nw>>1)&1, gn=(nw>>2)&1;
    int b=od&1, fo=(od>>1)&1, go=(od>>2)&1;
    if(fo+go+a==fn+gn+b){ pairs[npairs][0]=nw; pairs[npairs][1]=od; npairs++; }
  }
}

// apply: out = T v
void apply(Layer *L, const double *v, double *out){
  int n=L->n, C=L->C, R=L->R;
  uint64_t N = 1ULL<<n, S = 1ULL<<(n+C+1);
  double *st=L->st;
  memset(out,0,sizeof(double)*N);
  int nh0 = L->vper ? (1<<C) : 1;
  for(int h0=0; h0<nh0; h0++){
    // init
    #pragma omp parallel for schedule(static)
    for(uint64_t x=0;x<S;x++){
      uint64_t sb = x & (N-1); uint64_t f = (x>>n) & ((1ULL<<C)-1); uint64_t g = x>>(n+C);
      double val=0;
      if(g==0){ if(!L->vper || f==(uint64_t)h0) val=v[sb]; }
      st[x]=val;
    }
    for(int j=0;j<R;j++){
      // row start: dangling left edge free; previous row's right dangling summed
      uint64_t G = 1ULL<<(n+C);
      #pragma omp parallel for schedule(static)
      for(uint64_t x=0;x<G;x++){ double s=st[x]+st[x+G]; st[x]=s; st[x+G]=s; }
      for(int i=0;i<C;i++){
        int s = j*C+i;
        uint64_t m0=1ULL<<s, m1=1ULL<<(n+i), m2=1ULL<<(n+C);
        // iterate over all indices with bits s, n+i, n+C zero
        uint64_t groups = S>>3;
        #pragma omp parallel for schedule(static)
        for(uint64_t y=0;y<groups;y++){
          // expand y into x with three zero bits at positions s < n+i < n+C
          uint64_t x=y;
          uint64_t lo = x & (m0-1); x = ((x>>s)<<(s+1)) | lo;
          lo = x & (m1-1); x = ((x>>(n+i))<<(n+i+1)) | lo;
          lo = x & (m2-1); x = ((x>>(n+C))<<(n+C+1)) | lo;
          double o[8], w[8];
          for(int k=0;k<8;k++){ uint64_t idx=x | ((k&1)?m0:0) | ((k&2)?m1:0) | ((k&4)?m2:0); o[k]=st[idx]; w[k]=0; }
          for(int p=0;p<npairs;p++) w[pairs[p][0]] += o[pairs[p][1]];
          for(int k=0;k<8;k++){ uint64_t idx=x | ((k&1)?m0:0) | ((k&2)?m1:0) | ((k&4)?m2:0); st[idx]=w[k]; }
        }
      }
    }
    // finish
    #pragma omp parallel for schedule(static)
    for(uint64_t a=0;a<N;a++){
      double acc=0;
      if(L->vper){ uint64_t base=a|((uint64_t)h0<<n); acc = st[base]+st[base|(1ULL<<(n+C))]; }
      else for(uint64_t fg=0; fg<(1ULL<<(C+1)); fg++) acc += st[a | (fg<<n)];
      out[a]+=acc;
    }
  }
}

int main(int argc, char**argv){
  // usage: layer R C vper mode [iters]
  // mode 0: read vector from stdin (N doubles, text), print T v
  // mode 1: power iteration from all-ones, report Rayleigh & Collatz-Wielandt bounds; write vector to file argv[6]
  if(argc<5){fprintf(stderr,"usage\n");return 1;}
  Layer L; L.R=atoi(argv[1]); L.C=atoi(argv[2]); L.vper=atoi(argv[3]); int mode=atoi(argv[4]);
  L.n=L.R*L.C; init_pairs();
  uint64_t N=1ULL<<L.n, S=1ULL<<(L.n+L.C+1);
  L.st = malloc(sizeof(double)*S);
  double *v=malloc(sizeof(double)*N), *w=malloc(sizeof(double)*N);
  if(mode==0){
    for(uint64_t a=0;a<N;a++) if(scanf("%lf",&v[a])!=1) return 2;
    apply(&L,v,w);
    for(uint64_t a=0;a<N;a++) printf("%.17g\n",w[a]);
    return 0;
  }
  int iters = argc>5?atoi(argv[5]):100;
  for(uint64_t a=0;a<N;a++) v[a]=1.0;
  for(int it=1; it<=iters; it++){
    apply(&L,v,w);
    long double vv=0,vw=0,ww=0; double mn=1e300,mx=0;
    for(uint64_t a=0;a<N;a++){ vv+=(long double)v[a]*v[a]; vw+=(long double)v[a]*w[a]; ww+=(long double)w[a]*w[a];
      double r=w[a]/v[a]; if(r<mn)mn=r; if(r>mx)mx=r; }
    double rq=(double)(vw/vv);
    printf("it %d  RQ %.15g  CWmin %.15g  CWmax %.15g  relgap %.3e\n", it, rq, mn, mx, (mx-mn)/mx); fflush(stdout);
    double nrm = sqrtl(ww);
    for(uint64_t a=0;a<N;a++) v[a]=w[a]/nrm;
    if((mx-mn)/mx < 2e-14) break;
  }
  if(argc>6){ FILE*F=fopen(argv[6],"wb"); fwrite(v,sizeof(double),N,F); fclose(F);}  
  return 0;
}
