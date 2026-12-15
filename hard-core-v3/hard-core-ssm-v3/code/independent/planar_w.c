/* planar_w.c: copy of planar_free.c (independent side) with two added modes (2026-12-04):
     planar_w wcert LAT K LAMNUM LAMDEN QNUM QDEN P_1 ... P_{D-1}
        exact weighted Collatz-Wielandt check  P_deg(s) (Mx)_s * 2^20 <= (2^20-1) 2^40 x_s  for
        every state s, in unsigned 128-bit integers, for an integer x > 0 built here.  P_d/2^40 must
        be rigorous upper bounds for alpha(d) (from psi_j_iv.py).  Non-root states must have
        deg <= D-1 (checked); the root (deg D, never re-entered: checked) gets the trivial bound
        P_D = D * 2^40 >= D^{q-1} >= sup Psi_D (G <= 1, sum t^p <= D).
        LAMNUM..QDEN are only used for the float diagnostics (float alpha(d) from xi).
     planar_w lam LAT K QLO QHI QSTEP LAMGUESS [GOLDTOL]
        float lambda*(q) grid scan + golden-section refinement (no Perron/CW of M).
   ------------------------------------------------------------------------------------------
   Independent second implementation (written from the spec only) of free walks of the
   pruned (history-dependent Weitz) tree on planar lattices: square (check), honeycomb,
   triangular.  Brute force, finite-memory automaton (translations only), Perron root,
   exact Collatz-Wielandt certificate, and the degree-weighted criterion lambda*(q).

   Geometry.  Directions are indexed so that at every vertex the directions are in ccw order.
     sq : (1,0),(0,1),(-1,0),(0,-1)                       back(d_in) = d_in+2 mod 4
     tri: (1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)          back(d_in) = d_in+3 mod 6
     hc : A(i,j) --d0--> B(i,j), --d1--> B(i-1,j), --d2--> B(i,j-1)   (angles 90,210,330)
          B(i,j) --d0--> A(i,j), --d1--> A(i+1,j), --d2--> A(i,j+1)   (angles 270,30,150)
          the edge index is the same from both ends, so back(d_in) = d_in.
   Position of an out-direction o at a vertex entered by d_in: pos = (o - back(d_in)) mod D,
   pos in 1..D-1 (ccw starting just after the back edge).  rank(pos) = R[pos-1].
   Kill: v_j adjacent to v_i, 1 <= i <= j-2, and rank_i(v_{i+1}) < rank_i(v_j).

   Memory rule (automaton): the state is the stored suffix u_0..u_L of the walk (u_L = current
   vertex) as (sublattice of u_0, steps).  After appending a step, trim the oldest stored vertex
   while  (#steps stored) + dist_G(oldest, current) > K.  Self-avoidance only against stored
   vertices; a kill by u_t only for 1 <= t <= L-1 (u_{t-1}, u_t, u_{t+1} stored).
   Every free walk is accepted, and the state is a function of the walk, so
   a_n (automaton paths of length n from the root) >= #free walks of length n.

   Usage:
     planar_free brute LAT N [R] [startpar]
     planar_free autom LAT K [R] [BRUTE_N] [q_lo q_hi q_step lamguess]
   LAT in {sq,hc,tri}.  Default R: sq 021, hc 01, tri 03421.
   Build: gcc -O2 -fopenmp planar_free.c -o planar_free -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <omp.h>
#include <sys/resource.h>
typedef unsigned __int128 u128;

static int LAT, D; static char RS[8];
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

/* vertex = (x,y,s) */
static void nb(int x,int y,int s,int d,int*X,int*Y,int*S){
  if(LAT==0){ static const int dx[4]={1,0,-1,0},dy[4]={0,1,0,-1}; *X=x+dx[d];*Y=y+dy[d];*S=0; }
  else if(LAT==2){ static const int dx[6]={1,0,-1,-1,0,1},dy[6]={0,1,1,0,-1,-1}; *X=x+dx[d];*Y=y+dy[d];*S=0; }
  else { static const int ax[3]={0,-1,0},ay[3]={0,0,-1};
    if(s==0){*X=x+ax[d];*Y=y+ay[d];*S=1;} else {*X=x-ax[d];*Y=y-ay[d];*S=0;} }
}
static int back(int din){ return LAT==0?(din+2)&3: LAT==2?(din+3)%6: din; }
static int pos(int o,int din){ return ((o-back(din))%D+D)%D; }
static int rnk(int o,int din){ int p=pos(o,din); if(p==0){fprintf(stderr,"bug: back position\n");exit(1);} return RS[p-1]-'0'; }
/* direction from (x,y,s) to (X,Y,S), or -1 if not adjacent */
static int dirto(int x,int y,int s,int X,int Y,int S){
  for(int d=0;d<D;d++){int a,b,c; nb(x,y,s,d,&a,&b,&c); if(a==X&&b==Y&&c==S) return d;} return -1;
}

/* ---------------- brute force ---------------- */
#define BG 128
static int bidx[BG][BG][2]; static int bx[64],by[64],bs[64],bd[64]; static long long bcnt[64]; static int BN;
static void brec(int n){
  bcnt[n]++; if(n==BN) return;
  for(int o=0;o<D;o++){
    int X,Y,S; nb(bx[n],by[n],bs[n],o,&X,&Y,&S);
    if(bidx[X][Y][S]>=0) continue;
    int bad=0;
    for(int e=0;e<D && !bad;e++){ int a,b,c; nb(X,Y,S,e,&a,&b,&c); int i=bidx[a][b][c];
      if(i<1 || i>n-1) continue;          /* i <= j-2 with j = n+1 */
      int toj=dirto(bx[i],by[i],bs[i],X,Y,S);
      if(rnk(bd[i+1],bd[i]) < rnk(toj,bd[i])) bad=1; }
    if(bad) continue;
    bx[n+1]=X;by[n+1]=Y;bs[n+1]=S;bd[n+1]=o; bidx[X][Y][S]=n+1;
    brec(n+1);
    bidx[X][Y][S]=-1;
  }
}
static void brute(int N,int par,long long*out){
  BN=N; memset(bidx,-1,sizeof bidx); memset(bcnt,0,sizeof bcnt);
  bx[0]=by[0]=BG/2; bs[0]=par; bidx[BG/2][BG/2][par]=0; brec(0);
  for(int n=0;n<=N;n++) out[n]=bcnt[n];
}

/* ---------------- graph distance table (BFS) ---------------- */
static int DR; static int16_t *dtab;   /* dtab[s0][s1][dx+DR][dy+DR] */
#define DT(s0,s1,dx,dy) dtab[(((size_t)(s0)*2+(s1))*(2*DR+1)+((dx)+DR))*(2*DR+1)+((dy)+DR)]
static void build_dist(int K){
  DR=K+3; int W=2*DR+1; dtab=malloc(sizeof(int16_t)*4*W*W);
  for(size_t i=0;i<(size_t)4*W*W;i++) dtab[i]=INT16_MAX;
  int *q=malloc(sizeof(int)*3*2*W*W);
  for(int s0=0;s0<2;s0++){
    if(LAT!=1 && s0==1) continue;
    int h=0,t=0; DT(s0,s0,0,0)=0; q[t++]=0;q[t++]=0;q[t++]=s0;
    while(h<t){ int x=q[h++],y=q[h++],s=q[h++]; int dd=DT(s0,s,x,y);
      for(int d=0;d<D;d++){int X,Y,S; nb(x,y,s,d,&X,&Y,&S); if(abs(X)>DR||abs(Y)>DR) continue;
        if(DT(s0,S,X,Y)==INT16_MAX){DT(s0,S,X,Y)=dd+1; q[t++]=X;q[t++]=Y;q[t++]=S;}} }
  }
  free(q);
}
static int dist(int x0,int y0,int s0,int x1,int y1,int s1){
  int dx=x1-x0, dy=y1-y0; if(abs(dx)>DR||abs(dy)>DR) return 1<<20; return DT(s0,s1,dx,dy);
}

/* ---------------- automaton ---------------- */
/* key: bits 0..5 L, bit 6 parity of u_0, bits 7..9 first step (absolute), then (L-1) relative
   steps pos-1 with PB bits each */
static int PB, K;
static uint64_t *hk; static uint32_t *hv; static uint64_t hmask;
static uint64_t *keys; static uint64_t nst, kcap;
static uint64_t hsh(uint64_t x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static void hinsert(uint64_t key,uint32_t id){ uint64_t h=hsh(key)&hmask; while(hk[h]!=~0ULL) h=(h+1)&hmask; hk[h]=key; hv[h]=id; }
static uint32_t getid(uint64_t key){
  uint64_t h=hsh(key)&hmask;
  while(hk[h]!=~0ULL){ if(hk[h]==key) return hv[h]; h=(h+1)&hmask; }
  if(nst==kcap){kcap*=2; keys=realloc(keys,kcap*8); if(!keys){fprintf(stderr,"oom\n");exit(1);}}
  keys[nst]=key; uint32_t id=(uint32_t)nst++;
  if(nst*2>hmask+1){ /* grow */
    free(hk); free(hv); hmask=hmask*2+1; hk=malloc((hmask+1)*8); hv=malloc((hmask+1)*4);
    if(!hk||!hv){fprintf(stderr,"oom hash\n");exit(1);}
    memset(hk,0xff,(hmask+1)*8); for(uint64_t i=0;i<nst;i++) hinsert(keys[i],(uint32_t)i);
  } else { hk[h]=key; hv[h]=id; }
  return id;
}
static uint64_t encode(int L,int par,const int*st){
  if(L>63||(10+(L>0?L-1:0)*PB)>64){fprintf(stderr,"key overflow\n");exit(1);}
  uint64_t k=(uint64_t)L|((uint64_t)par<<6);
  if(L>0) k|=(uint64_t)st[0]<<7;
  for(int i=1;i<L;i++) k|=(uint64_t)(pos(st[i],st[i-1])-1)<<(10+PB*(i-1));
  return k;
}
static int decode(uint64_t k,int*par,int*st){
  int L=k&63; *par=(k>>6)&1; if(L>0) st[0]=(k>>7)&7;
  for(int i=1;i<L;i++){ int p=(int)((k>>(10+PB*(i-1)))&((1u<<PB)-1))+1; st[i]=(back(st[i-1])+p)%D; }
  return L;
}
static uint32_t *dst, *rp; static uint64_t ne, ecap;
static uint8_t *deg;
static uint32_t N;

static void build(int startpar){
  hmask=(1ULL<<20)-1; hk=malloc((hmask+1)*8); hv=malloc((hmask+1)*4); memset(hk,0xff,(hmask+1)*8);
  kcap=1<<20; keys=malloc(kcap*8); ecap=1<<22; dst=malloc(ecap*4);
  uint64_t rpcap=1<<20; rp=malloc(rpcap*4);
  int st[80]; getid(encode(0,startpar,st));
  int ux[80],uy[80],us[80];
  for(uint64_t q=0;q<nst;q++){
    if(q+2>rpcap){rpcap*=2; rp=realloc(rp,rpcap*4);}
    rp[q]=(uint32_t)ne;
    int par, L=decode(keys[q],&par,st);
    ux[0]=uy[0]=0; us[0]=par;
    for(int i=0;i<L;i++) nb(ux[i],uy[i],us[i],st[i],&ux[i+1],&uy[i+1],&us[i+1]);
    for(int o=0;o<D;o++){
      int X,Y,S; nb(ux[L],uy[L],us[L],o,&X,&Y,&S); int bad=0;
      for(int t=0;t<=L&&!bad;t++) if(ux[t]==X&&uy[t]==Y&&us[t]==S) bad=1;
      if(bad) continue;
      for(int t=1;t<=L-1&&!bad;t++){
        int b=dirto(ux[t],uy[t],us[t],X,Y,S); if(b<0) continue;
        if(rnk(st[t],st[t-1]) < rnk(b,st[t-1])) bad=1;
      }
      if(bad) continue;
      int n=L+1; st[L]=o; ux[n]=X;uy[n]=Y;us[n]=S;
      int s0=0; while((n-s0)+dist(ux[s0],uy[s0],us[s0],X,Y,S)>K) s0++;
      uint32_t d=getid(encode(n-s0,us[s0],st+s0));
      if(ne==ecap){ecap*=2; dst=realloc(dst,ecap*4); if(!dst){fprintf(stderr,"oom edges\n");exit(1);}}
      dst[ne++]=d;
    }
  }
  if(ne>=(1ULL<<32)){fprintf(stderr,"too many edges\n");exit(1);}
  rp[nst]=(uint32_t)ne; N=(uint32_t)nst;
  free(hk); free(hv); free(keys); hk=0; keys=0;
  deg=malloc(N); for(uint32_t i=0;i<N;i++) deg[i]=(uint8_t)(rp[i+1]-rp[i]);
}

/* power iteration for rho(diag(wt[deg]) M); v warm start (positive); returns bracket */
static double *v,*w;
static void power(const double*wt,double tol,int maxit,double*plo,double*phi,int*pit,int verbose){
  double lo=0,hi=1e300; int it; const double SIG=0.5;
  for(it=0;it<maxit;it++){
    double mx=0;
    #pragma omp parallel for schedule(static,65536) reduction(max:mx)
    for(uint32_t i=0;i<N;i++){ double s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=v[dst[e]]; s*=wt[deg[i]]; w[i]=s; if(s>mx) mx=s; }
    int chk=(it%20==19);
    if(chk){ double vmax=0; for(uint32_t i=0;i<N;i++) if(v[i]>vmax) vmax=v[i];
      double l2=1e300,h2=0,thr=vmax*1e-200;
      #pragma omp parallel for schedule(static,65536) reduction(min:l2) reduction(max:h2)
      for(uint32_t i=0;i<N;i++) if(v[i]>thr){ double r=w[i]/v[i]; if(r<l2) l2=r; if(r>h2) h2=r; }
      lo=l2; hi=h2; }
    #pragma omp parallel for schedule(static,65536)
    for(uint32_t i=0;i<N;i++) w[i]=(w[i]+SIG*v[i])/(mx+SIG);
    double*t=v;v=w;w=t;
    if(verbose && chk && it%2000==1999){ printf("    it %d bracket [%.12f, %.12f]\n",it+1,lo,hi); fflush(stdout); }
    if(chk && hi-lo<tol*hi) break;
  }
  *plo=lo; *phi=hi; *pit=it+1;
}

/* xi_q(k) in double */
static double xi(double lam,double q,int k){
  double a=0,b=1;
  for(int r=0;r<200;r++){ double t=0.5*(a+b); double g=(1-t)*(1+lam*pow(1-t,k))-k*t; if(g>0) a=t; else b=t; }
  double t=0.5*(a+b), F=lam*pow(1-t,k), f=t*F/(1+F);
  return pow(k,q-1)*pow(f,q/2);
}
static void alphas(double lam,double q,double*wt){
  wt[0]=0; double m=0; for(int d=1;d<=D;d++){ double x=xi(lam,q,d); if(x>m) m=x; wt[d]=m; }
}
static double rho_at(double lam,double q,int*its){
  double wt[8],lo,hi; int it; alphas(lam,q,wt); power(wt,1e-11,200000,&lo,&hi,&it,0); *its=it; return 0.5*(lo+hi);
}
/* solve rho=1 by secant in log-log; returns lam* */
static double lamstar(double q,double guess,int verbose){
  double l0=guess, l1=guess*1.02; int it0,it1;
  double r0=rho_at(l0,q,&it0), r1=rho_at(l1,q,&it1);
  for(int s=0;s<40;s++){
    double g0=log(r0), g1=log(r1);
    if(fabs(g1)<1e-10) break;
    double x0=log(l0), x1=log(l1); double x2=x1-g1*(x1-x0)/(g1-g0);
    if(x2>x1+0.3) x2=x1+0.3;
    if(x2<x1-0.3) x2=x1-0.3;
    l0=l1; r0=r1; l1=exp(x2); r1=rho_at(l1,q,&it1);
    if(verbose){ printf("      q=%.4f lam=%.10f rho=%.12f (%d it)\n",q,l1,r1,it1); fflush(stdout); }
    if(fabs(l1-l0)<1e-9*l1) break;
  }
  return l1;
}

int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: see source\n");return 1;}
  const char*lat=argv[2];
  if(!strcmp(lat,"sq")){LAT=0;D=4;strcpy(RS,"021");PB=2;}
  else if(!strcmp(lat,"hc")){LAT=1;D=3;strcpy(RS,"01");PB=1;}
  else if(!strcmp(lat,"tri")){LAT=2;D=6;strcpy(RS,"03421");PB=3;}
  else {fprintf(stderr,"bad lattice\n");return 1;}
  if((!strcmp(argv[1],"brute")||!strcmp(argv[1],"autom")) && argc>4 && strcmp(argv[4],"-")) strcpy(RS,argv[4]);  /* wcert/lam: default R only */
  if((int)strlen(RS)!=D-1){fprintf(stderr,"rank string length\n");return 1;}
  if(!strcmp(argv[1],"brute")){
    int Nn=atoi(argv[3]); int par=argc>5?atoi(argv[5]):0; long long c[64];
    double t0=now(); brute(Nn,par,c);
    printf("brute %s R=%s start=%c n=0..%d:",lat,RS,LAT==1?(par?'B':'A'):'-',Nn);
    for(int n=0;n<=Nn;n++) printf(" %lld",c[n]);
    printf("\n");
    if(Nn>0) printf("  ratio c_n/c_{n-1} last: %.6f   c_n^(1/n): %.6f  time %.2fs\n",(double)c[Nn]/c[Nn-1],pow((double)c[Nn],1.0/Nn),now()-t0);
    return 0;
  }

  if(!strcmp(argv[1],"wcert")){
    K=atoi(argv[3]);
    double lamf=atof(argv[4])/atof(argv[5]), qf=atof(argv[6])/atof(argv[7]);
    if(argc<8+D-1){fprintf(stderr,"need P_1..P_%d\n",D-1);return 1;}
    uint64_t P[8]; P[0]=0; for(int d=1;d<D;d++){ P[d]=strtoull(argv[7+d],0,10); if(P[d]>=(1ULL<<43)){fprintf(stderr,"P too big\n");return 1;} }
    P[D]=(uint64_t)D<<40;
    double t0=now(); build_dist(K); build(0); double t1=now();
    uint64_t dc[8]={0}; int anom=0; for(uint32_t i=0;i<N;i++){ dc[deg[i]]++; if(i!=0 && deg[i]>=D) anom|=1; }
    for(uint64_t e=0;e<ne;e++) if(dst[e]==0) anom|=2;
    printf("wcert %s R=%s K=%d lam=%s/%s q=%s/%s: states=%u edges=%llu build=%.1fs deg(root)=%d anomalies=%d deg-hist:",
      lat,RS,K,argv[4],argv[5],argv[6],argv[7],N,(unsigned long long)ne,t1-t0,deg[0],anom);
    for(int d=0;d<=D;d++) printf(" %llu",(unsigned long long)dc[d]);
    printf("\n  P/2^40:"); for(int d=1;d<=D;d++) printf(" %.12f",ldexp((double)P[d],-40));
    double fa[8]; alphas(lamf,qf,fa); printf("\n  float alpha(d)=max_{k<=d} xi(k):"); for(int d=1;d<D;d++) printf(" %.12f",fa[d]);
    printf("\n"); fflush(stdout);
    if(anom){printf("ANOMALY: non-root state with deg >= D or edge into root\n");return 1;}
    double wt[8]; for(int d=0;d<=D;d++) wt[d]=ldexp((double)P[d],-40);
    v=malloc((size_t)N*8); w=malloc((size_t)N*8); for(uint32_t i=0;i<N;i++) v[i]=1;
    double lo,hi; int it; double t2=now();
    power(wt,1e-11,400000,&lo,&hi,&it,1);
    printf("  power: iters=%d bracket=[%.12f, %.12f] time=%.1fs\n",it,lo,hi,now()-t2); fflush(stdout);
    uint64_t *x=malloc((size_t)N*8), *mx=malloc((size_t)N*8);
    double vmax=0; for(uint32_t i=0;i<N;i++) if(v[i]>vmax) vmax=v[i];
    for(uint32_t i=0;i<N;i++) x[i]=(uint64_t)floor(ldexp(v[i]/vmax,40))+1;
    double rhop=hi*(1+1e-9); const u128 RHSC=(((u128)1<<20)-1)<<40;
    for(int ref=0;ref<=300;ref++){
      #pragma omp parallel for schedule(static,65536)
      for(uint32_t i=0;i<N;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]]; mx[i]=s; }
      uint64_t ch=0,nf=0; double worst=0;
      #pragma omp parallel for schedule(static,65536) reduction(+:ch,nf) reduction(max:worst)
      for(uint32_t i=0;i<N;i++){
        double r=wt[deg[i]]*(double)mx[i]/(double)x[i]; if(r>worst) worst=r;
        if(((u128)P[deg[i]]*mx[i])<<20 > RHSC*x[i]) nf++;
        if(r>rhop){ uint64_t need=(uint64_t)ceil(wt[deg[i]]*(double)mx[i]/rhop)+1; if(need>x[i]){x[i]=need;ch++;} }
      }
      printf("  refine %d: max ratio %.10f exact failures %llu raised %llu\n",ref,worst,(unsigned long long)nf,(unsigned long long)ch); fflush(stdout);
      if(nf==0||ch==0) break;
    }
    /* final independent exact pass, Mx recomputed from scratch */
    uint64_t xmax=0; for(uint32_t i=0;i<N;i++){ if(x[i]==0){printf("x zero\n");return 1;} if(x[i]>xmax) xmax=x[i]; }
    if(xmax>=(1ULL<<60)){printf("x too large\n");return 1;}
    uint64_t fails=0; long double worst=0, worstnr=0; uint32_t warg=0;
    for(uint32_t i=0;i<N;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]];
      u128 lhs=((u128)P[deg[i]]*s)<<20, rhs=RHSC*x[i]; if(lhs>rhs) fails++;
      long double r=(long double)P[deg[i]]*(long double)s/((long double)x[i]*ldexpl(1.0L,40));
      if(r>worst){worst=r;warg=i;} if(i!=0&&r>worstnr) worstnr=r; }
    printf("  WCERT %s K=%d lam=%s/%s q=%s/%s: %s failures=%llu max ratio=%.9Lf (state %u deg %d) excl.root=%.9Lf xmax=2^%.2f time=%.1fs\n",
      lat,K,argv[4],argv[5],argv[6],argv[7],fails?"FAIL":"PASS",(unsigned long long)fails,worst,warg,deg[warg],worstnr,log2((double)xmax),now()-t0);
    { struct rusage ru; getrusage(RUSAGE_SELF,&ru); printf("  total time %.1fs maxrss %.0f MB\n",now()-t0,ru.ru_maxrss/1024.0); }
    return fails?2:0;
  }
  if(!strcmp(argv[1],"lam")){
    K=atoi(argv[3]); double qlo=atof(argv[4]),qhi=atof(argv[5]),qst=atof(argv[6]),guess=atof(argv[7]);
    double gtol=argc>8?atof(argv[8]):2e-3;
    double t0=now(); build_dist(K); build(0);
    printf("lam %s R=%s K=%d states=%u build %.1fs\n",lat,RS,K,N,now()-t0); fflush(stdout);
    v=malloc((size_t)N*8); w=malloc((size_t)N*8); for(uint32_t i=0;i<N;i++) v[i]=1;
    double best=0,bq=0;
    for(double q=qlo;q<=qhi+1e-9;q+=qst){
      double ls=lamstar(q,guess,0); guess=ls; double wt[8]; alphas(ls,q,wt);
      printf("  LAMSTAR %s K=%d q=%.5f lam*=%.8f alpha(1..%d)=",lat,K,q,ls,D-1); for(int d=1;d<D;d++) printf(" %.6f",wt[d]);
      printf(" (%.0fs)\n",now()-t0); fflush(stdout);
      if(ls>best){best=ls;bq=q;}
    }
    if(qst>0 && qhi>qlo){
      double a=fmax(qlo,bq-qst), b=fmin(qhi,bq+qst); const double gr=0.6180339887498949;
      double c1=b-gr*(b-a), c2=a+gr*(b-a); double f1=lamstar(c1,best,0), f2=lamstar(c2,best,0);
      while(b-a>gtol){ if(f1>f2){b=c2;c2=c1;f2=f1;c1=b-gr*(b-a);f1=lamstar(c1,f2,0);} else {a=c1;c1=c2;f1=f2;c2=a+gr*(b-a);f2=lamstar(c2,f1,0);}
        printf("    golden [%.5f,%.5f] f1=%.8f f2=%.8f (%.0fs)\n",a,b,f1,f2,now()-t0); fflush(stdout); }
      double qb=f1>f2?c1:c2, lb=fmax(f1,f2); if(best>lb){lb=best;qb=bq;}
      printf("  BEST %s K=%d: q=%.5f lam*=%.8f (q range [%.3f,%.3f]) time=%.0fs\n",lat,K,qb,lb,qlo,qhi,now()-t0);
    }
    return 0;
  }
  K=atoi(argv[3]); int BNn=argc>5?atoi(argv[5]):0;
  double t0=now(); build_dist(K); build(0); double t1=now();
  uint64_t dc[8]={0}; for(uint32_t i=0;i<N;i++) dc[deg[i]]++;
  int rootin=0; for(uint64_t e=0;e<ne;e++) if(dst[e]==0) rootin=1;
  printf("autom %s R=%s K=%d: states=%u edges=%llu build=%.1fs root-has-in-edge=%d deg-hist:",lat,RS,K,N,(unsigned long long)ne,t1-t0,rootin);
  for(int d=0;d<=D;d++) printf(" %llu",(unsigned long long)dc[d]);
  printf("\n"); fflush(stdout);
  v=malloc((size_t)N*8); w=malloc((size_t)N*8);
  if(BNn>0){
    long long bc[64]; brute(BNn,0,bc);
    double *c=v,*c2=w; memset(c,0,(size_t)N*8); c[0]=1; int firstdiff=-1, viol=0;
    printf("  n  a_n(autom)  brute\n");
    for(int n=0;n<=BNn;n++){ double s=0; for(uint32_t i=0;i<N;i++) s+=c[i];
      printf("  %d %.0f %lld\n",n,s,bc[n]);
      if((long long)s!=bc[n] && firstdiff<0) firstdiff=n; if(s<(double)bc[n]) viol=1;
      memset(c2,0,(size_t)N*8); for(uint32_t i=0;i<N;i++) if(c[i]!=0) for(uint32_t e=rp[i];e<rp[i+1];e++) c2[dst[e]]+=c[i];
      double*t=c;c=c2;c2=t; }
    printf("  first n with a_n != brute: %d ; a_n < brute anywhere: %s\n",firstdiff,viol?"YES (BUG)":"no"); fflush(stdout);
  }
  /* Perron root of M */
  double wt1[8]; for(int d=0;d<8;d++) wt1[d]=1;
  for(uint32_t i=0;i<N;i++) v[i]=1;
  double lo,hi; int it; double t2=now();
  power(wt1,1e-13,400000,&lo,&hi,&it,1);
  printf("  power: iters=%d bracket=[%.13f, %.13f] time=%.1fs\n",it,lo,hi,now()-t2); fflush(stdout);
  /* exact Collatz-Wielandt certificate: integer x>0, max_i (Mx)_i/x_i as an exact rational */
  { double t3=now(); uint64_t *x=malloc((size_t)N*8), *mx=malloc((size_t)N*8);
    double vmax=0; for(uint32_t i=0;i<N;i++) if(v[i]>vmax) vmax=v[i];
    for(uint32_t i=0;i<N;i++) x[i]=(uint64_t)floor(ldexp(v[i]/vmax,40))+1;
    double lamp=hi*(1+2e-12);
    uint64_t bn=0,bdd=1; uint32_t barg=0;
    for(int ref=0;ref<=100;ref++){
      #pragma omp parallel for schedule(static,65536)
      for(uint32_t i=0;i<N;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]]; mx[i]=s; }
      bn=0;bdd=1;barg=0;
      for(uint32_t i=0;i<N;i++) if((u128)mx[i]*bdd>(u128)bn*x[i]){bn=mx[i];bdd=x[i];barg=i;}
      if((double)bn/bdd<=lamp) break;
      uint64_t ch=0;
      for(uint32_t i=0;i<N;i++){ uint64_t need=(uint64_t)ceil((double)mx[i]/lamp); if(need>x[i]){x[i]=need;ch++;} }
      printf("    refine %d: ratio %.13f raised %llu\n",ref,(double)bn/bdd,(unsigned long long)ch);
      if(ch==0) break;
    }
    /* exact max ratio for the FINAL x (the loop may stop at ref=100 after raising x) */
    #pragma omp parallel for schedule(static,65536)
    for(uint32_t i=0;i<N;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]]; mx[i]=s; }
    bn=0;bdd=1;barg=0;
    for(uint32_t i=0;i<N;i++) if((u128)mx[i]*bdd>(u128)bn*x[i]){bn=mx[i];bdd=x[i];barg=i;}
    /* independent final exact pass */
    uint64_t xmax=0; int ok=1;
    for(uint32_t i=0;i<N;i++){ if(x[i]==0) ok=0; if(x[i]>xmax) xmax=x[i]; }
    if(xmax>=(1ULL<<58)) ok=0;
    for(uint32_t i=0;i<N&&ok;i++){ uint64_t s=0; for(uint32_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]];
      if((u128)s*bdd>(u128)bn*x[i]) ok=0; }
    u128 P=(u128)bn*10000000000ULL; u128 qq=P/bdd; if(qq*bdd<P) qq++;
    printf("  CERT %s K=%d: %s  rho(M) <= %llu/%llu <= %llu.%010llu  (attained at state %u; xmax=2^%.1f) time=%.1fs\n",
      lat,K,ok?"PASS":"FAIL",(unsigned long long)bn,(unsigned long long)bdd,(unsigned long long)(qq/10000000000ULL),
      (unsigned long long)(qq%10000000000ULL),barg,log2((double)xmax),now()-t3); fflush(stdout);
    free(x); free(mx);
  }
  /* degree-weighted criterion */
  if(argc>9){
    double qlo=atof(argv[6]),qhi=atof(argv[7]),qst=atof(argv[8]),guess=atof(argv[9]);
    double best=0,bq=0; double t4=now();
    for(double q=qlo;q<=qhi+1e-9;q+=qst){
      double ls=lamstar(q,guess,0); guess=ls;
      double wt[8]; alphas(ls,q,wt);
      printf("  LAMSTAR %s K=%d q=%.4f lam*=%.8f  alpha(1..%d)=",lat,K,q,ls,D-1); for(int d=1;d<D;d++) printf(" %.6f",wt[d]);
      printf("  (%.0fs)\n",now()-t4); fflush(stdout);
      if(ls>best){best=ls;bq=q;}
    }
    /* golden refine around bq */
    double a=fmax(qlo,bq-qst), b=fmin(qhi,bq+qst); const double gr=0.6180339887498949;
    double c1=b-gr*(b-a), c2=a+gr*(b-a); double f1=lamstar(c1,best,0), f2=lamstar(c2,best,0);
    while(b-a>2e-3){ if(f1>f2){b=c2;c2=c1;f2=f1;c1=b-gr*(b-a);f1=lamstar(c1,f2,0);} else {a=c1;c1=c2;f1=f2;c2=a+gr*(b-a);f2=lamstar(c2,f1,0);} }
    double qb=f1>f2?c1:c2, lb=fmax(f1,f2); if(best>lb){lb=best;qb=bq;}
    printf("  BEST %s K=%d: q=%.4f lam*=%.8f (q range [%.3f,%.3f]) time=%.0fs\n",lat,K,qb,lb,qlo,qhi,now()-t4);
  }
  { struct rusage ru; getrusage(RUSAGE_SELF,&ru); printf("  total time %.1fs  maxrss %.0f MB\n",now()-t0,ru.ru_maxrss/1024.0); }
  return 0;
}
