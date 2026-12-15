/* arch_free.c -- independent checker (2026-12-04), written from the paper's spec (draft.tex §§2,5,6)
   without reading src/pt_lattice_w.c or src/w_check.c.  Free walks of the history-dependent Weitz
   tree on a periodic planar lattice given as a .lat file (problems/saw/src/lattices), the kill
   automaton (translation lumping only, one root per vertex class), brute-force counts, a replay
   harness, the Perron root, and the exact degree-weighted Collatz-Wielandt certificate.

   Lattice.  "N V", then V lines "x y deg dx_1 dy_1 ... dx_deg dy_deg": vertices at integer points,
   periodic under (N,0),(0,N); class = (x mod N, y mod N).  Rotation at a class = ccw order of the
   displacement vectors (atan2).  rotcheck.py certifies, for every file used, that this is a
   cellular torus embedding (V-E+F = 0) with simple, closed faces of the right vertex type.

   Rule (draft §6).  A walk entering v_i (i >= 1) by the edge v_{i-1}v_i: the other edges at v_i get
   positions 1..deg-1 counter-clockwise starting after the back edge; rank(pos) = RS[pos-1].
   Kill: v_j ~ v_i with 1 <= i <= j-2 and rank_i(v_{i+1}) < rank_i(v_j).  No kills at i = 0 (T^+).

   Automaton.  State = stored suffix u_0..u_L (u_L current) as (class of u_0, steps).  Step to X:
   reject if X is stored, or if a kill by a stored u_t with 1 <= t <= L-1 (u_{t-1},u_t,u_{t+1} all
   stored).  Then trim: drop the oldest while (#stored steps) + dist(oldest, X) > K, dist = graph
   distance (BFS, exact up to K).  Roots = empty suffixes, one per class (ids 0..V-1).

   Usage (OMP_NUM_THREADS controls threads):
     arch_free brute LAT RS N                     free-walk counts from every class, n = 0..N
     arch_free autom LAT RS K [BN]                automaton; counts vs brute and replay harness to BN;
                                                  unweighted Perron root (float) + exact CW bound
     arch_free wcert LAT RS K P_1 .. P_{D-1}      exact check P_deg(s)(M'x)_s 2^20 <= (2^20-1)2^40 x_s
                                                  over all non-root states s (P_d/2^40 >= alpha(d))
     arch_free lam LAT RS K QLO QHI QSTEP GUESS   float lambda*(q) scan (diagnostic only)
   Build: gcc -O2 -fopenmp -o arch_free arch_free.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <omp.h>
#include <sys/resource.h>
typedef unsigned __int128 u128;
#define MAXC 64
#define MAXD 8
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

static int NP, V, D, MS = 1;                    /* period, classes, max degree, max |step| */
static int CXc[MAXC], CYc[MAXC], DG[MAXC], EX[MAXC][MAXD], EY[MAXC][MAXD], NBC[MAXC][MAXD], REV[MAXC][MAXD];
static int RPOS[MAXC][MAXD], ROT[MAXC][MAXD];
static int CID[32][32];
static char RS[16]; static int RANK[MAXD];
static int md(int a){ int r = a % NP; return r < 0 ? r + NP : r; }
static int cid(int x,int y){ return CID[md(x)][md(y)]; }

static void load(const char *fn){
  FILE *f = fopen(fn,"r"); if(!f){perror(fn);exit(1);}
  if(fscanf(f,"%d %d",&NP,&V)!=2||NP<1||NP>32||V<1||V>MAXC){fprintf(stderr,"bad header\n");exit(1);}
  for(int a=0;a<32;a++) for(int b=0;b<32;b++) CID[a][b]=-1;
  for(int c=0;c<V;c++){
    int x,y,d; if(fscanf(f,"%d %d %d",&x,&y,&d)!=3||d<1||d>MAXD){fprintf(stderr,"bad line\n");exit(1);}
    if(CID[md(x)][md(y)]>=0){fprintf(stderr,"dup class\n");exit(1);}
    CID[md(x)][md(y)]=c; CXc[c]=md(x); CYc[c]=md(y); DG[c]=d; if(d>D) D=d;
    for(int k=0;k<d;k++){ if(fscanf(f,"%d %d",&EX[c][k],&EY[c][k])!=2){fprintf(stderr,"bad edge\n");exit(1);}
      if(abs(EX[c][k])>MS) MS=abs(EX[c][k]);
      if(abs(EY[c][k])>MS) MS=abs(EY[c][k]); }
  }
  fclose(f);
  for(int c=0;c<V;c++){
    for(int k=0;k<DG[c];k++){
      int nc=cid(CXc[c]+EX[c][k],CYc[c]+EY[c][k]); if(nc<0){fprintf(stderr,"edge to non-vertex\n");exit(1);}
      NBC[c][k]=nc; REV[c][k]=-1;
      for(int i=0;i<DG[nc];i++) if(EX[nc][i]==-EX[c][k]&&EY[nc][i]==-EY[c][k]) REV[c][k]=i;
      if(REV[c][k]<0){fprintf(stderr,"asymmetric\n");exit(1);}
    }
    /* ccw order by angle */
    int ord[MAXD]; double ang[MAXD];
    for(int k=0;k<DG[c];k++){ ord[k]=k; ang[k]=atan2((double)EY[c][k],(double)EX[c][k]); }
    for(int a=0;a<DG[c];a++) for(int b=a+1;b<DG[c];b++) if(ang[ord[b]]<ang[ord[a]]){int t=ord[a];ord[a]=ord[b];ord[b]=t;}
    for(int a=0;a+1<DG[c];a++) if(ang[ord[a]]==ang[ord[a+1]]){fprintf(stderr,"collinear edges\n");exit(1);}
    for(int a=0;a<DG[c];a++){ ROT[c][a]=ord[a]; RPOS[c][ord[a]]=a; }
  }
}
static void setrank(const char *s){
  strcpy(RS,s); if((int)strlen(RS)!=D-1){fprintf(stderr,"rank string must have %d digits\n",D-1);exit(1);}
  for(int i=0;i<D-1;i++) RANK[i+1]=RS[i]-'0';
  for(int c=0;c<V;c++) if(DG[c]!=D){fprintf(stderr,"non-regular lattice not supported\n");exit(1);}
}
/* position (1..deg-1) of out-edge e at class c entered through back-edge b */
static inline int posof(int c,int b,int e){ int p=RPOS[c][e]-RPOS[c][b]; if(p<0) p+=DG[c]; return p; }
static inline int rk(int c,int b,int e){ int p=posof(c,b,e); if(p==0){fprintf(stderr,"bug: back position\n");exit(1);} return RANK[p]; }
static inline int edgeto(int c,int dx,int dy){ for(int k=0;k<DG[c];k++) if(EX[c][k]==dx&&EY[c][k]==dy) return k; return -1; }

/* ---------------- distance table ---------------- */
static int DRB; static int16_t *DT;
#define DTI(c,dx,dy) DT[((size_t)(c)*(2*DRB+1)+((dx)+DRB))*(2*DRB+1)+((dy)+DRB)]
static void build_dist(int K){
  DRB=K*MS+2; int W=2*DRB+1; DT=malloc(sizeof(int16_t)*(size_t)V*W*W);
  for(size_t i=0;i<(size_t)V*W*W;i++) DT[i]=INT16_MAX;
  int *q=malloc(sizeof(int)*2*W*W);
  for(int c0=0;c0<V;c0++){
    int h=0,t=0; DTI(c0,0,0)=0; q[t++]=0;q[t++]=0;
    while(h<t){ int x=q[h++],y=q[h++]; int c=cid(CXc[c0]+x,CYc[c0]+y); int dd=DTI(c0,x,y);
      for(int k=0;k<DG[c];k++){ int X=x+EX[c][k],Y=y+EY[c][k]; if(abs(X)>DRB||abs(Y)>DRB) continue;
        if(DTI(c0,X,Y)==INT16_MAX){DTI(c0,X,Y)=dd+1; q[t++]=X;q[t++]=Y;}}}
  }
  free(q);
}
/* exact if the true distance is <= K (paths of length <= K stay within K*MS of the start) */
static inline int dist(int c0,int dx,int dy){ if(abs(dx)>DRB||abs(dy)>DRB) return 1<<20; return DTI(c0,dx,dy); }

/* ---------------- automaton ---------------- */
static int K, PB;
static u128 *keys; static uint64_t nst, kcap;
static uint32_t *ht; static uint64_t hmask;
static uint64_t hsh(u128 k){ uint64_t x=(uint64_t)k ^ ((uint64_t)(k>>64)*0x9E3779B97F4A7C15ULL); x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static int64_t lookup(u128 key){ uint64_t h=hsh(key)&hmask; while(ht[h]!=UINT32_MAX){ if(keys[ht[h]]==key) return ht[h]; h=(h+1)&hmask; } return -1; }
static uint32_t getid(u128 key){
  uint64_t h=hsh(key)&hmask;
  while(ht[h]!=UINT32_MAX){ if(keys[ht[h]]==key) return ht[h]; h=(h+1)&hmask; }
  if(nst==kcap){kcap*=2; keys=realloc(keys,kcap*sizeof(u128)); if(!keys){fprintf(stderr,"oom keys\n");exit(1);}}
  keys[nst]=key; uint32_t id=(uint32_t)nst++; ht[h]=id;
  if(nst*2>hmask+1){ free(ht); hmask=hmask*2+1; ht=malloc((hmask+1)*4); if(!ht){fprintf(stderr,"oom ht\n");exit(1);}
    memset(ht,0xff,(hmask+1)*4);
    for(uint64_t i=0;i<nst;i++){ uint64_t g=hsh(keys[i])&hmask; while(ht[g]!=UINT32_MAX) g=(g+1)&hmask; ht[g]=(uint32_t)i; } }
  return id;
}
/* key: bits 0..5 class of u_0, 6..12 L, 13..15 st[0] (absolute), then L-1 relative positions (pos-1) */
static u128 encode(int c0,int L,const int *st){
  if(L>127 || 16+(L>0?L-1:0)*PB>128){fprintf(stderr,"key overflow (L=%d)\n",L);exit(1);}
  u128 k=(u128)c0 | ((u128)L<<6);
  if(L>0) k|=(u128)st[0]<<13;
  int c=c0;
  for(int i=1;i<L;i++){ int b=REV[c][st[i-1]]; c=NBC[c][st[i-1]]; k|=(u128)(posof(c,b,st[i])-1)<<(16+PB*(i-1)); }
  return k;
}
static int decode(u128 k,int *c0,int *st){
  *c0=(int)(k&63); int L=(int)((k>>6)&127); if(L>0) st[0]=(int)((k>>13)&7);
  int c=*c0;
  for(int i=1;i<L;i++){ int b=REV[c][st[i-1]]; c=NBC[c][st[i-1]]; int p=(int)((k>>(16+PB*(i-1)))&((1u<<PB)-1))+1;
    st[i]=ROT[c][(RPOS[c][b]+p)%DG[c]]; }
  return L;
}
static uint64_t *rp; static uint32_t *dst; static uint8_t *lab, *deg; static uint64_t ne, ecap; static uint32_t NS;

/* successor of a suffix (c0, st[0..L-1]) by out-edge o of the current vertex; returns 0 if rejected,
   else 1 and the new (c0', L', st') in place (st must have room for L+1) */
static int step(int *pc0,int *pL,int *st,int o,int *ux,int *uy,int *uc){
  int c0=*pc0, L=*pL;
  ux[0]=CXc[c0]; uy[0]=CYc[c0]; uc[0]=c0;
  for(int i=0;i<L;i++){ ux[i+1]=ux[i]+EX[uc[i]][st[i]]; uy[i+1]=uy[i]+EY[uc[i]][st[i]]; uc[i+1]=NBC[uc[i]][st[i]]; }
  int X=ux[L]+EX[uc[L]][o], Y=uy[L]+EY[uc[L]][o], C=NBC[uc[L]][o];
  for(int t=0;t<=L;t++) if(ux[t]==X&&uy[t]==Y) return 0;
  for(int t=1;t<=L-1;t++){
    int e=edgeto(uc[t],X-ux[t],Y-uy[t]); if(e<0) continue;
    int b=REV[uc[t-1]][st[t-1]];
    if(rk(uc[t],b,st[t]) < rk(uc[t],b,e)) return 0;
  }
  st[L]=o; int n=L+1; ux[n]=X; uy[n]=Y; uc[n]=C;
  int s0=0; while((n-s0)+dist(uc[s0],X-ux[s0],Y-uy[s0])>K) s0++;
  if(s0==n){fprintf(stderr,"trimmed everything (K too small)\n");exit(1);}
  if(s0>0) memmove(st,st+s0,sizeof(int)*(n-s0));
  *pc0=uc[s0]; *pL=n-s0; return 1;
}
static void build(void){
  hmask=(1ULL<<20)-1; ht=malloc((hmask+1)*4); memset(ht,0xff,(hmask+1)*4);
  kcap=1<<20; keys=malloc(kcap*sizeof(u128)); ecap=1<<22; dst=malloc(ecap*4); lab=malloc(ecap);
  uint64_t rpcap=1<<20; rp=malloc(rpcap*8);
  int st[160]; for(int c=0;c<V;c++) getid(encode(c,0,st));
  int ux[160],uy[160],uc[160];
  for(uint64_t q=0;q<nst;q++){
    if(q+2>rpcap){rpcap*=2; rp=realloc(rp,rpcap*8);}
    rp[q]=ne;
    int c0; int L=decode(keys[q],&c0,st);
    int cur=c0; for(int i=0;i<L;i++) cur=NBC[cur][st[i]];
    for(int o=0;o<DG[cur];o++){
      int c1=c0,L1=L,s1[160]; memcpy(s1,st,sizeof(int)*L);
      if(!step(&c1,&L1,s1,o,ux,uy,uc)) continue;
      uint32_t d=getid(encode(c1,L1,s1));
      if(ne==ecap){ecap*=2; dst=realloc(dst,ecap*4); lab=realloc(lab,ecap); if(!dst||!lab){fprintf(stderr,"oom edges\n");exit(1);}}
      dst[ne]=d; lab[ne]=(uint8_t)o; ne++;
    }
  }
  rp[nst]=ne; NS=(uint32_t)nst;
  deg=malloc(NS); for(uint32_t i=0;i<NS;i++) deg[i]=(uint8_t)(rp[i+1]-rp[i]);
}

/* ---------------- brute force + replay harness ---------------- */
static int BN, BW; static int *bidx; static int bx[200],by[200],bc[200],bin[200],bout[200];
static long long bcnt[MAXC][200]; static int bcls;
static uint32_t hsid[200]; static long long hviol, hdegviol, hkeyviol, hnodes;
#define BI(x,y) bidx[((x)+BW)*(2*BW+1)+((y)+BW)]
/* plain brute force: full history, kills at indices 1 <= i <= j-2 */
static void brec(int n){
  bcnt[bcls][n]++; if(n==BN) return;
  int c=bc[n];
  for(int o=0;o<DG[c];o++){
    int X=bx[n]+EX[c][o], Y=by[n]+EY[c][o], C=NBC[c][o];
    if(BI(X,Y)>=0) continue;
    int bad=0;
    for(int e=0;e<DG[C]&&!bad;e++){ int i=BI(X+EX[C][e],Y+EY[C][e]); if(i<1||i>n-1) continue;
      int toj=REV[C][e];                         /* edge at v_i pointing to X */
      if(rk(bc[i],bin[i],bout[i]) < rk(bc[i],bin[i],toj)) bad=1; }
    if(bad) continue;
    bout[n]=o; bx[n+1]=X; by[n+1]=Y; bc[n+1]=C; bin[n+1]=REV[c][o]; BI(X,Y)=n+1;
    brec(n+1);
    BI(X,Y)=-1;
  }
}
/* second, history-based recomputation of the state for the harness */
static int hs0[200]; static int CTRL=0;  /* CTRL=1 (env): reverse the kill comparison in the replay enumerator only (negative control) */
static void brec2(int n){
  bcnt[bcls][n]++; if(n==BN) return;
  int c=bc[n]; int nchild=0;
  for(int o=0;o<DG[c];o++){
    int X=bx[n]+EX[c][o], Y=by[n]+EY[c][o], C=NBC[c][o];
    if(BI(X,Y)>=0) continue;
    int bad=0;
    for(int e=0;e<DG[C]&&!bad;e++){ int i=BI(X+EX[C][e],Y+EY[C][e]); if(i<1||i>n-1) continue;
      int toj=REV[C][e];
      if(CTRL ? rk(bc[i],bin[i],bout[i]) > rk(bc[i],bin[i],toj) : rk(bc[i],bin[i],bout[i]) < rk(bc[i],bin[i],toj)) bad=1; }
    if(bad) continue;
    nchild++;
    bout[n]=o; bx[n+1]=X; by[n+1]=Y; bc[n+1]=C; bin[n+1]=REV[c][o];
    hnodes++;
    uint32_t s=hsid[n]; int64_t found=-1;
    for(uint64_t e=rp[s];e<rp[s+1];e++) if(lab[e]==o){found=dst[e];break;}
    int ok=1;
    if(found<0){ hviol++; ok=0; }
    /* history-based trimmed suffix: s0 nondecreasing, pop while (steps)+dist > K */
    int s0=hs0[n]; while((n+1-s0)+dist(bc[s0],X-bx[s0],Y-by[s0])>K) s0++;
    hs0[n+1]=s0;
    int st[200]; for(int i=s0;i<=n;i++) st[i-s0]=bout[i];
    int64_t id=lookup(encode(bc[s0],n+1-s0,st));
    if(ok && id!=(int64_t)found){ hkeyviol++; ok=0; }
    if(ok){ hsid[n+1]=(uint32_t)found;
      BI(X,Y)=n+1; brec2(n+1); }
    else if(CTRL){ hsid[n+1]=hsid[n]; hs0[n+1]=hs0[n]; }
    BI(X,Y)=-1;
  }
  if(nchild>(int)deg[hsid[n]]) hdegviol++;
}
static void brute(int N,int cls,int withh){
  BN=N; bcls=cls; BW=(N+2)*MS+NP+2; size_t W=2*BW+1; bidx=malloc(sizeof(int)*W*W); for(size_t i=0;i<W*W;i++) bidx[i]=-1;
  memset(bcnt[cls],0,sizeof bcnt[cls]);
  bx[0]=CXc[cls]; by[0]=CYc[cls]; bc[0]=cls; bin[0]=-1; BI(bx[0],by[0])=0;
  if(withh){ hsid[0]=cls; hs0[0]=0; brec2(0); } else brec(0);
  free(bidx);
}

/* ---------------- power iteration ---------------- */
static double *pv,*pw;
static void power(const double *wt,uint32_t lo0,double tol,int maxit,double *plo,double *phi,int *pit){
  double lo=0,hi=1e300; int it; const double SIG=0.5;
  for(it=0;it<maxit;it++){
    double mx=0;
    #pragma omp parallel for schedule(static,65536) reduction(max:mx)
    for(uint32_t i=lo0;i<NS;i++){ double s=0; for(uint64_t e=rp[i];e<rp[i+1];e++) s+=pv[dst[e]]; s*=wt[deg[i]]; pw[i]=s; if(s>mx) mx=s; }
    int chk=(it%20==19);
    if(chk){ double vmax=0; for(uint32_t i=lo0;i<NS;i++) if(pv[i]>vmax) vmax=pv[i];
      double l2=1e300,h2=0,thr=vmax*1e-200;
      for(uint32_t i=lo0;i<NS;i++) if(pv[i]>thr){ double r=pw[i]/pv[i]; if(r<l2) l2=r; if(r>h2) h2=r; }
      lo=l2; hi=h2; }
    #pragma omp parallel for schedule(static,65536)
    for(uint32_t i=lo0;i<NS;i++) pw[i]=(pw[i]+SIG*pv[i])/(mx+SIG);
    double *t=pv;pv=pw;pw=t;
    if(chk && hi-lo<tol*hi) break;
  }
  *plo=lo; *phi=hi; *pit=it+1;
}
static double xi(double lam,double q,int k){
  double a=0,b=1;
  for(int r=0;r<200;r++){ double t=0.5*(a+b); double g=(1-t)*(1+lam*pow(1-t,k))-k*t; if(g>0) a=t; else b=t; }
  double t=0.5*(a+b), F=lam*pow(1-t,k), f=t*F/(1+F);
  return pow(k,q-1)*pow(f,q/2);
}
static void alphas(double lam,double q,double *wt){ wt[0]=0; double m=0; for(int d=1;d<=MAXD-1;d++){ double x=xi(lam,q,d); if(x>m) m=x; wt[d]=m; } }

static void report_build(const char *lat,double t0){
  uint64_t dc[MAXD+1]={0}; int rootin=0, maxnr=0;
  for(uint32_t i=0;i<NS;i++){ dc[deg[i]]++; if(i>=(uint32_t)V && deg[i]>maxnr) maxnr=deg[i]; }
  for(uint64_t e=0;e<ne;e++) if(dst[e]<(uint32_t)V) rootin=1;
  printf("autom %s R=%s K=%d: states=%u (roots %d) edges=%llu build=%.1fs edge-into-root=%d max-nonroot-deg=%d deg-hist:",
    lat,RS,K,NS,V,(unsigned long long)ne,now()-t0,rootin,maxnr);
  for(int d=0;d<=D;d++) printf(" %llu",(unsigned long long)dc[d]);
  printf("\n"); fflush(stdout);
  if(rootin||maxnr>D-1){printf("ANOMALY\n");exit(3);}
}

int main(int argc,char **argv){
  if(argc<5){fprintf(stderr,"usage: see source\n");return 1;}
  load(argv[2]); setrank(argv[3]); if(getenv("CTRL")) CTRL=atoi(getenv("CTRL"));
  PB=1; while((1<<PB)<D-1) PB++;
  const char *lat=strrchr(argv[2],'/'); lat=lat?lat+1:argv[2];
  printf("# %s: N=%d classes=%d deg=%d maxstep=%d rank=%s; ccw order per class:",lat,NP,V,D,MS,RS);
  for(int c=0;c<V;c++){ printf(" ["); for(int a=0;a<DG[c];a++) printf("%d",ROT[c][a]); printf("]"); }
  printf("\n");
  if(!strcmp(argv[1],"brute")){
    int Nn=atoi(argv[4]); double t0=now();
    for(int c=0;c<V;c++){ brute(Nn,c,0);
      printf("brute %s R=%s class %d n=0..%d:",lat,RS,c,Nn); for(int n=0;n<=Nn;n++) printf(" %lld",bcnt[c][n]); printf("\n"); }
    printf("  time %.1fs\n",now()-t0); return 0;
  }
  K=atoi(argv[4]); if(K<2){fprintf(stderr,"K>=2\n");return 1;}
  double t0=now(); build_dist(K); build(); report_build(lat,t0);
  if(!strcmp(argv[1],"autom")){
    int BNn=argc>5?atoi(argv[5]):0;
    pv=malloc((size_t)NS*8); pw=malloc((size_t)NS*8);
    if(BNn>0){
      for(int c=0;c<V;c++){
        hviol=hdegviol=hkeyviol=hnodes=0; brute(BNn,c,1);
        /* automaton counts from root c */
        double *a=pv,*b=pw; memset(a,0,(size_t)NS*8); a[c]=1; int firstdiff=-1, less=0;
        printf("  class %d: n a_n brute:",c);
        for(int n=0;n<=BNn;n++){ double s=0; for(uint32_t i=0;i<NS;i++) s+=a[i];
          printf(" %d:%.0f/%lld",n,s,bcnt[c][n]); if((long long)s!=bcnt[c][n]&&firstdiff<0) firstdiff=n; if(s<(double)bcnt[c][n]) less=1;
          memset(b,0,(size_t)NS*8); for(uint32_t i=0;i<NS;i++) if(a[i]!=0) for(uint64_t e=rp[i];e<rp[i+1];e++) b[dst[e]]+=a[i];
          double *t=a;a=b;b=t; }
        printf("\n    first n with a_n != c_n: %d; a_n < c_n anywhere: %s; harness: %lld free nodes, rejected %lld, state mismatch %lld, degree violations %lld\n",
          firstdiff,less?"YES (BUG)":"no",hnodes,hviol,hkeyviol,hdegviol); fflush(stdout);
      }
    }
    double wt1[MAXD+1]; for(int d=0;d<=MAXD;d++) wt1[d]=1;
    for(uint32_t i=0;i<NS;i++) pv[i]=1;
    double lo,hi; int it; power(wt1,V,1e-13,400000,&lo,&hi,&it);
    printf("  Perron(M') float bracket [%.12f, %.12f] its=%d\n",lo,hi,it); fflush(stdout);
    return 0;
  }
  if(!strcmp(argv[1],"lam")){
    double qlo=atof(argv[5]),qhi=atof(argv[6]),qst=atof(argv[7]),guess=atof(argv[8]);
    pv=malloc((size_t)NS*8); pw=malloc((size_t)NS*8); for(uint32_t i=0;i<NS;i++) pv[i]=1;
    for(double q=qlo;q<=qhi+1e-12;q+=qst){
      double l0=guess,l1=guess*1.01,r0,r1,wt[MAXD+1],lo,hi; int it;
      alphas(l0,q,wt); power(wt,V,1e-11,200000,&lo,&hi,&it); r0=0.5*(lo+hi);
      alphas(l1,q,wt); power(wt,V,1e-11,200000,&lo,&hi,&it); r1=0.5*(lo+hi);
      for(int s=0;s<40;s++){ double g0=log(r0),g1=log(r1); if(fabs(g1)<1e-11) break;
        double x0=log(l0),x1=log(l1),x2=x1-g1*(x1-x0)/(g1-g0); if(x2>x1+0.3)x2=x1+0.3; if(x2<x1-0.3)x2=x1-0.3;
        l0=l1;r0=r1;l1=exp(x2); alphas(l1,q,wt); power(wt,V,1e-11,200000,&lo,&hi,&it); r1=0.5*(lo+hi);
        if(fabs(l1-l0)<1e-10*l1) break; }
      printf("  LAMSTAR %s K=%d q=%.5f lam*=%.8f (%.0fs)\n",lat,K,q,l1,now()-t0); fflush(stdout); guess=l1;
    }
    return 0;
  }
  if(!strcmp(argv[1],"wcert")){
    if(argc<4+D){fprintf(stderr,"need P_1..P_%d\n",D-1);return 1;}
    uint64_t P[MAXD+1]={0}; for(int d=1;d<D;d++){ P[d]=strtoull(argv[4+d],0,10); if(P[d]>=(1ULL<<43)){fprintf(stderr,"P too big\n");return 1;} }
    printf("  P/2^40:"); for(int d=1;d<D;d++) printf(" %.12f",ldexp((double)P[d],-40)); printf("\n");
    for(int d=2;d<D;d++) if(P[d]<P[d-1]) printf("  note: P not monotone (allowed: each P_d is a bound for alpha(d))\n");
    double wt[MAXD+1]={0}; for(int d=0;d<D;d++) wt[d]=ldexp((double)P[d],-40);
    pv=malloc((size_t)NS*8); pw=malloc((size_t)NS*8); for(uint32_t i=0;i<NS;i++) pv[i]=1;
    double lo,hi; int it; double t2=now(); power(wt,V,1e-11,400000,&lo,&hi,&it);
    printf("  weighted Perron float bracket [%.12f, %.12f] its=%d time %.1fs\n",lo,hi,it,now()-t2); fflush(stdout);
    uint64_t *x=malloc((size_t)NS*8), *mx=malloc((size_t)NS*8);
    double vmax=0; for(uint32_t i=V;i<NS;i++) if(pv[i]>vmax) vmax=pv[i];
    for(uint32_t i=0;i<NS;i++) x[i]= i<(uint32_t)V ? 1 : (uint64_t)floor(ldexp(pv[i]/vmax,40))+1;
    double rhop=hi*(1+1e-9); const u128 RHSC=(((u128)1<<20)-1)<<40;
    for(int ref=0;ref<=300;ref++){
      uint64_t ch=0,nf=0; double worst=0;
      #pragma omp parallel for schedule(static,65536)
      for(uint32_t i=V;i<NS;i++){ uint64_t s=0; for(uint64_t e=rp[i];e<rp[i+1];e++) s+=x[dst[e]]; mx[i]=s; }
      for(uint32_t i=V;i<NS;i++){
        double r=wt[deg[i]]*(double)mx[i]/(double)x[i]; if(r>worst) worst=r;
        if((((u128)P[deg[i]]*mx[i])<<20) > RHSC*x[i]) nf++;
        if(r>rhop){ uint64_t need=(uint64_t)ceil(wt[deg[i]]*(double)mx[i]/rhop)+1; if(need>x[i]){x[i]=need;ch++;} } }
      printf("  refine %d: max ratio %.10f exact failures %llu raised %llu\n",ref,worst,(unsigned long long)nf,(unsigned long long)ch); fflush(stdout);
      if(nf==0||ch==0) break;
    }
    uint64_t xmax=0; for(uint32_t i=V;i<NS;i++){ if(x[i]==0){printf("x zero\n");return 1;} if(x[i]>xmax) xmax=x[i]; }
    if(xmax>=(1ULL<<58)){printf("x too large\n");return 1;}
    uint64_t fails=0; long double worst=0; uint32_t warg=V;
    for(uint32_t i=V;i<NS;i++){ u128 s=0; for(uint64_t e=rp[i];e<rp[i+1];e++){ if(dst[e]<(uint32_t)V){printf("edge into root\n");return 1;} s+=x[dst[e]]; }
      u128 lhs=((u128)P[deg[i]]*s)<<20, rhs=RHSC*x[i]; if(lhs>rhs) fails++;
      long double r=(long double)P[deg[i]]*(long double)s/((long double)x[i]*ldexpl(1.0L,40)); if(r>worst){worst=r;warg=i;} }
    printf("  WCERT %s R=%s K=%d P=",lat,RS,K); for(int d=1;d<D;d++) printf("%s%llu",d>1?",":"",(unsigned long long)P[d]);
    printf(": %s failures=%llu non-root states=%u max ratio=%.9Lf (state %u deg %d) xmax=2^%.2f time=%.1fs\n",
      fails?"FAIL":"PASS",(unsigned long long)fails,NS-V,worst,warg,deg[warg],log2((double)xmax),now()-t0);
    struct rusage ru; getrusage(RUSAGE_SELF,&ru); printf("  maxrss %.0f MB\n",ru.ru_maxrss/1024.0);
    return fails?2:0;
  }
  fprintf(stderr,"unknown mode\n"); return 1;
}
