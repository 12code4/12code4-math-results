/* check5tw/tw.c -- TWISTED copy of check4/tw.c (2026-12-07).
 * Only change: the wrap column edges from row k-1 to row 0 are twisted by b:
 *   (i,k-1) ~ ((i-b) mod m, 0), i.e. the layer is Z^2/<(m,0),(b,k)>.
 * b = 0 is exactly check4.  Wrap edge g_{i0} (1 = points +j, into (i0,0)) has
 * lower end (i0+b mod m, k-1); so at the top row the frontier U must equal
 * rot_b(g) with U_i = g_{(i-b) mod m}.  Usage gains b after k.
 *
 * Original check4 header follows.
 * Layer: m x k torus, site (i,j), bit s = i + m*j.  Rows j = bits m*j..m*j+m-1.
 * Horizontal edges: row edges (i,j)-(i+1 mod m,j) and column edges
 * (i,j)-(i,j+1) for j<k-1, wrap (i,k-1)-((i-b) mod m,0): 2mk edges.  T(a,b) = #orientations of these edges with
 * horizontal in-degree 2 - a_s + b_s at every site s.
 *
 * Method (row transfer, exact, unsigned __int128):
 *   T(a,b) = sum over column-edge orientations J of prod_rows CYC(c^(j)),
 *   c_i^(j) = 1 - a_i + b_i - L_i + U_i, L = column edges entering row j from
 *   below (1 = points +j), U = column edges leaving row j upward (1 = +j),
 *   CYC(c) = #orientations of the m-cycle of row edges with in-degree c.
 *   Outer loop over the m wrap edges g (row k-1 -> row 0).  Sweep rows
 *   r = 0..k-1 with state F_r[f][x], x = (a on rows < r, b on rows >= r),
 *   f = orientation of the column edges between rows r-1 and r (f = g at r=0).
 *   Flux conservation: popcount(x) = p - |g| + |f|, so F_r[f] is stored as a
 *   vector over the colex-ranked sector of that popcount.
 *   One row step, for each "rest" (x without row r):
 *     G[e]  = sum_{b,L: b-L=e} F_r[L][rest+b]           e in {-1,0,1}^m
 *     H[h]  = sum_e CYC(1+e+h) G[e]                      h in {-1,0,1}^m
 *     F_{r+1}[U][rest+a] = H[U-a].
 *   At the end F_k[g][a] is the g-part of (Tw)(a); sum over g.
 *
 * Overflow: every entry of every F_r is a sum, over orientations of the edges
 * already processed (which together with x fix the b-values of processed rows),
 * of one value w(b) each; so it is <= 2^(2mk) * max w.  With mk <= 24 and
 * w < 2^79 this is < 2^127 < 2^128.  The final sum over g is a sum over
 * disjoint sets of orientations of all 2mk edges, so also < 2^(2mk+79).
 * The program checks 2mk + bits(max w) <= 127 and aborts otherwise.
 *
 * Usage:
 *   tw cert m k p vec.bin out_prefix   -> exact certificate for sector p
 *       (vector of doubles in colex order; w = ceil(v*2^K), K = 79 - exponent
 *        of max v, entries < 1 or nonpositive/nonfinite -> 1)
 *       writes out_prefix.cand (candidate rows: rank w Tw) and prints summary
 *   tw matrix m k p                   -> prints the full sector matrix (small)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef unsigned __int128 u128;
typedef uint64_t u64;

static int M, K, N;            /* layer m x k, N = m*k sites */
static int TB;                 /* twist b, 0 <= b < m */
static int rotb(int g){ int u=0; for(int i=0;i<M;i++) if(g>>i&1) u|=1<<((i+TB)%M); return u; } /* U_i = g_{i-b} */
static u64 BIN[65][65];
static u64 *Rrow;              /* Rrow[(j*(1<<M) + y)*(N+1) + n] */
static int CYC[729];           /* index base-3 c (digit i = c_i in 0..2), m<=6 */
static int POW3[8];

static void init_binom(void){
  for(int n=0;n<=64;n++){BIN[n][0]=1;for(int r=1;r<=n;r++)BIN[n][r]=(r>n)?0:BIN[n-1][r-1]+(r<=n-1?BIN[n-1][r]:0);}
}
static u64 colex_rank(u64 x){ u64 r=0; int t=0; for(int s=0;s<N;s++) if(x>>s&1){t++; r+=BIN[s][t];} return r; }
static u64 colex_unrank(u64 r,int q){ /* x with popcount q and given rank */
  u64 x=0; for(int t=q;t>=1;t--){ int c=t-1; while(BIN[c+1][t]<=r) c++; r-=BIN[c][t]; x|=1ULL<<c; } return x; }

/* CYC: orientations x_i of edge (i,i+1 mod m), x_i=1: points i->i+1.
   indeg(i) = x_{i-1} + 1 - x_i. Brute force over 2^m. */
static void init_cyc(void){
  POW3[0]=1; for(int i=1;i<8;i++)POW3[i]=3*POW3[i-1];
  memset(CYC,0,sizeof CYC);
  for(int o=0;o<(1<<M);o++){ int idx=0;
    for(int i=0;i<M;i++){ int xm=(o>>((i+M-1)%M))&1, xi=(o>>i)&1; int c=xm+1-xi; idx+=c*POW3[i]; }
    CYC[idx]++; }
}
static void init_rrow(void){
  int Y=1<<M; Rrow=calloc((size_t)K*Y*(N+1),sizeof(u64));
  for(int j=0;j<K;j++)for(int y=0;y<Y;y++)for(int n=0;n<=N;n++){
    u64 r=0; int u=0; for(int i=0;i<M;i++) if(y>>i&1){u++; if(n+u<=64) r+=BIN[M*j+i][n+u];}
    Rrow[((size_t)j*Y+y)*(N+1)+n]=r; }
}
#define RR(j,y,n) Rrow[((size_t)(j)*(1<<M)+(y))*(N+1)+(n)]

/* triples for H: for each s (=|b|-|L| = sum e, shifted by M), list (e,h,cyc) */
typedef struct {int e,h,c;} trip;
static trip *TR[16]; static int NTR[16];
static int digsum3(int idx){ int s=0; for(int i=0;i<M;i++){ s+=idx%3-1; idx/=3;} return s; }
static void init_trip(void){
  int n3=POW3[M];
  for(int s=-M;s<=M;s++){ int cnt=0; TR[s+M]=malloc(sizeof(trip)*n3*n3);
    for(int e=0;e<n3;e++){ if(digsum3(e)!=s) continue;
      for(int h=0;h<n3;h++){ if(digsum3(h)!=-s) continue;
        int idx=0, ok=1, ee=e, hh=h;
        for(int i=0;i<M;i++){ int c=1+(ee%3-1)+(hh%3-1); ee/=3; hh/=3; if(c<0||c>2){ok=0;break;} idx+=c*POW3[i]; }
        if(ok && CYC[idx]) { TR[s+M][cnt++] = (trip){e,h,CYC[idx]}; } } }
    NTR[s+M]=cnt; }
}
/* e-index of (b,L): digit i = b_i - L_i + 1 */
static int EIDX[64][64];
static void init_eidx(void){ for(int b=0;b<(1<<M);b++)for(int L=0;L<(1<<M);L++){ int idx=0; for(int i=0;i<M;i++) idx+=(((b>>i)&1)-((L>>i)&1)+1)*POW3[i]; EIDX[b][L]=idx; } }

/* Apply T to w (sector p) -> out (exact). w indexed by colex rank in sector p. */
static void applyT(int p, const u128 *w, u128 *out){
  int Y=1<<M; u64 secsize=BIN[N][p];
  memset(out,0,sizeof(u128)*secsize);
  u128 *F[64], *Fn[64]; u64 fsz[64];
  for(int g=0; g<Y; g++){
    int gpop=__builtin_popcount(g); int gt=rotb(g);
    /* F_0: only f=g, x=b, popcount p */
    for(int f=0;f<Y;f++){ F[f]=NULL; }
    F[g]=malloc(sizeof(u128)*secsize); fsz[g]=secsize;
    for(u64 i=0;i<secsize;i++) F[g][i]=w[i];
    for(int r=0;r<K;r++){
      for(int U=0;U<Y;U++){ int q=p-gpop+__builtin_popcount(U); Fn[U]=NULL; fsz[U]=0;
        if(r==K-1 && U!=gt) continue;
        if(q<0||q>N) continue; fsz[U]=BIN[N][q]; Fn[U]=malloc(sizeof(u128)*fsz[U]); }
      int restbits=N-M; u64 nrest=1ULL<<restbits; int lowbits=M*r;
      #pragma omp parallel for schedule(dynamic,4096)
      for(u64 t=0;t<nrest;t++){
        u64 low=t&((1ULL<<lowbits)-1), high=t>>lowbits;
        int cl=__builtin_popcountll(low), ch=__builtin_popcountll(high);
        int s=p-gpop-(cl+ch); if(s<-M||s>M) continue;
        /* partial ranks */
        u64 rlow=0; { int n=0; for(int j=0;j<r;j++){ int y=(low>>(M*j))&(Y-1); rlow+=RR(j,y,n); n+=__builtin_popcount(y);} }
        u64 rhigh[8];
        for(int d=0; d<=M; d++){ int n=cl+d; u64 rh=0; for(int j=r+1;j<K;j++){ int y=(high>>(M*(j-r-1)))&(Y-1); rh+=RR(j,y,n); n+=__builtin_popcount(y);} rhigh[d]=rh; }
        u128 G[729], H[729];
        int n3=POW3[M];
        for(int e=0;e<n3;e++){G[e]=0;H[e]=0;}
        for(int L=0;L<Y;L++){ if(!F[L]) continue; int pl=__builtin_popcount(L);
          for(int b=0;b<Y;b++){ int pb=__builtin_popcount(b); if(pb-pl!=s) continue;
            u64 rk=rlow+RR(r,b,cl)+rhigh[pb];
            G[EIDX[b][L]]+=F[L][rk]; } }
        trip *tr=TR[s+M]; int nt=NTR[s+M];
        for(int z=0;z<nt;z++) H[tr[z].h]+=(u128)tr[z].c*G[tr[z].e];
        for(int U=0;U<Y;U++){ if(!Fn[U]) continue; int pu=__builtin_popcount(U);
          for(int a=0;a<Y;a++){ int pa=__builtin_popcount(a); if(pa-pu!=s) continue;
            u64 rk=rlow+RR(r,a,cl)+rhigh[pa];
            Fn[U][rk]=H[EIDX[U][a]]; } }
      }
      for(int f=0;f<Y;f++){ free(F[f]); F[f]=Fn[f]; }
    }
    /* F[gt] is over sector p - gpop + gpop = p */
    for(u64 i=0;i<secsize;i++) out[i]+=F[gt][i];
    free(F[gt]);
  }
}

static void print_u128(FILE *fp, u128 v){ char buf[64]; int i=63; buf[i]=0; if(!v){fputs("0",fp);return;} while(v){ buf[--i]='0'+(int)(v%10); v/=10;} fputs(buf+i,fp); }

int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: tw cert m k b p vec out | tw matrix m k b p | tw applyint m k b p vec\n");return 1;}
  M=atoi(argv[2]); K=atoi(argv[3]); TB=atoi(argv[4]); for(int t=4;t<argc-1;t++) argv[t]=argv[t+1]; argc--; int p=atoi(argv[4]); N=M*K;
  if(M<2||M>6||K<2||N>40||p<0||p>N||TB<0||TB>=M){fprintf(stderr,"bad dims\n");return 1;}
  init_binom(); init_cyc(); init_rrow(); init_trip(); init_eidx();
  u64 sz=BIN[N][p];
  if(!strcmp(argv[1],"matrix")){
    u128 *w=calloc(sz,16); u128 *o=malloc(16*sz);
    for(u64 c=0;c<sz;c++){ memset(w,0,16*sz); w[c]=1; applyT(p,w,o);
      for(u64 r=0;r<sz;r++){ print_u128(stdout,o[r]); putchar(r+1<sz?' ':'\n'); } }
    return 0;
  }
  if(!strcmp(argv[1],"applyint")){ /* u64 little-endian vector -> decimal Tw, one per line */
    FILE *fp=fopen(argv[5],"rb"); u64 *w64=malloc(8*sz); if(!fp||fread(w64,8,sz,fp)!=sz){fprintf(stderr,"read\n");return 1;} fclose(fp);
    u128 *w=malloc(16*sz); for(u64 i=0;i<sz;i++) w[i]=w64[i];
    u128 *o=malloc(16*sz); applyT(p,w,o); for(u64 i=0;i<sz;i++){ print_u128(stdout,o[i]); putchar('\n'); } return 0; }
  if(!strcmp(argv[1],"cert")){
    if(argc<7){fprintf(stderr,"need vec out\n");return 1;}
    FILE *fp=fopen(argv[5],"rb"); if(!fp){perror("vec");return 1;}
    fseek(fp,0,SEEK_END); long fl=ftell(fp); fseek(fp,0,SEEK_SET);
    if((u64)fl!=8*sz){fprintf(stderr,"vector file size %ld != 8*C(%d,%d)=%llu\n",fl,N,p,(unsigned long long)(8*sz));return 1;}
    double *v=malloc(8*sz); if(fread(v,8,sz,fp)!=sz){fprintf(stderr,"read\n");return 1;} fclose(fp);
    double vmax=0; u64 bad=0; for(u64 i=0;i<sz;i++){ if(isfinite(v[i])&&v[i]>vmax) vmax=v[i]; if(!(isfinite(v[i])&&v[i]>0)) bad++; }
    if(!(vmax>0)){fprintf(stderr,"no positive entry\n");return 1;}
    /* w = ceil(v*2^KK), KK = 79 - exponent(vmax), so max w < 2^79 and 2mk + 79 <= 127 for mk <= 24 */
    int E; frexp(vmax,&E); int KK=79-E;
    u128 *w=malloc(16*sz); u128 wmax=0; u64 ones=0, inexact=0;
    for(u64 i=0;i<sz;i++){ double x=(isfinite(v[i])&&v[i]>0)?ldexp(v[i],KK):0.0; double c=ceil(x); if(c!=x) inexact++; u128 wi=(c<1.0)?1:(u128)c; if(c<1.0) ones++; w[i]=wi; if(wi>wmax)wmax=wi; }
    int wb=0; { u128 t=wmax; while(t){wb++; t>>=1;} }
    if(2*N+wb>127){fprintf(stderr,"overflow guard: 2mk+bits(wmax)=%d >127\n",2*N+wb);return 1;}
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    u128 *o=malloc(16*sz); applyT(p,w,o);
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    /* screen with long double, keep all candidates within 1e-16 relative (long double error ~1e-19) */
    long double best=-1; u64 zeros=0;
    for(u64 i=0;i<sz;i++){ long double rr=(long double)o[i]/(long double)w[i]; if(rr>best)best=rr; if(o[i]==0)zeros++; }
    char fn[4096]; snprintf(fn,sizeof fn,"%s.cand",argv[6]); FILE *cf=fopen(fn,"w");
    fprintf(cf,"# m=%d k=%d b=%d p=%d K=%d wmax_bits=%d nonpos_or_nonfinite_v=%llu w_clamped_to_1=%llu w_not_exactly_v*2^K=%llu zero_rows=%llu\n",M,K,TB,p,KK,wb,(unsigned long long)bad,(unsigned long long)ones,(unsigned long long)inexact,(unsigned long long)zeros);
    u64 nc=0;
    for(u64 i=0;i<sz;i++){ long double rr=(long double)o[i]/(long double)w[i];
      if(rr>=best*(1.0L-1e-16L)){ fprintf(cf,"%llu ",(unsigned long long)i); print_u128(cf,w[i]); fputc(' ',cf); print_u128(cf,o[i]); fputc('\n',cf); nc++; } }
    fclose(cf);
    /* also dump the sum check: sum_a (Tw)(a) and sum w (as decimal) */
    u128 tot=0; for(u64 i=0;i<sz;i++) tot+=o[i];
    printf("m=%d k=%d b=%d p=%d size=%llu K=%d wmax_bits=%d bad_v=%llu clamped=%llu inexact=%llu zero_rows=%llu candidates=%llu approx_max=%.17Lg time=%.2fs\n",
      M,K,TB,p,(unsigned long long)sz,KK,wb,(unsigned long long)bad,(unsigned long long)ones,(unsigned long long)inexact,(unsigned long long)zeros,(unsigned long long)nc,best,secs);
    printf("sumTw="); print_u128(stdout,tot); printf("\n");
    return 0;
  }
  fprintf(stderr,"unknown mode\n"); return 1;
}
