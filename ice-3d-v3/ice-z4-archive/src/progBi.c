/*
 * progB.c -- independent checker: exact (T V)(b) for the ice layer transfer matrix.
 *
 * Layer graph: Cayley multigraph of Z^d / Lambda (d = 2 or 3), sites numbered
 *   d=3: s = x + a*(y + c*z),  rows (a,0,0),(b,c,0),(dd,e,f)
 *   d=2: s = x + a*y,          rows (a,0),(b,c)
 * Every site s has layer degree 2d; layer in-degree must equal d - a_s + b_s.
 *
 * Method: edge-by-edge sweep.  For every site keep a counter k_s = a_s + (#processed
 * edges oriented into s).  A site with r processed edges stores k_s - lo(r) as a
 * mixed-radix digit, where k_s ranges over [lo(r), hi(r)]:
 *     lo(r) = max(amin, d + bmin - (2d - r)),  hi(r) = min(amax + r, d + bmax)
 * (amin=0,amax=1,bmin=0,bmax=1 unless the bit is fixed for a split run).
 * r=0: digit = a_s;  r=2d: digit = k_s - d - bmin = b_s - bmin.
 * Each edge {u,v} maps old -> new array:  new(k_u,k_v) = old(k_u, k_v-1) + old(k_u-1, k_v).
 * Arithmetic is modulo M for M in {2^64, 2^63-25} (+ 2^61-1 if needed); the exact integer
 * is rebuilt by Garner/CRT; the modulus product exceeds the Shearer bound maxV*Q^(n/2).
 *
 * Usage:
 *   progB plan.txt V.u64 out.txt [--dump dump.bin] [--threads k]
 * plan.txt:  dim, lattice, n, m, then m lines "u v" (edge order), then
 *            "A k s1..sk" (sites whose a-bit is split over), "B j t1..tj" (sites whose
 *            b-bit is split over).  The edge list is checked against the graph built here.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <sys/resource.h>
#include <omp.h>
#include <math.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static const u64 PR1 = 2305843009213693951ULL;      /* 2^61-1 (third modulus, only if needed) */
static const u64 PR2 = 9223372036854775783ULL;      /* 2^63-25 */

static int DIM, n, m;
static long L[6];
static int *EU, *EV;           /* edges in plan order */
static int nA, nB, *Aset, *Bset;

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void die(const char*s){ fprintf(stderr,"progB: %s\n",s); exit(1); }

static long floordiv(long x, long y){ long q = x / y; if ((x % y != 0) && ((x < 0) != (y < 0))) q--; return q; }

/* reduce point to box and return site number */
static int site_of(long x, long y, long z){
    if (DIM == 3){
        long a=L[0],b=L[1],c=L[2],d=L[3],e=L[4],f=L[5], q;
        q = floordiv(z,f); x -= q*d; y -= q*e; z -= q*f;
        q = floordiv(y,c); x -= q*b; y -= q*c;
        q = floordiv(x,a); x -= q*a;
        return (int)(x + a*(y + c*z));
    } else {
        long a=L[0],b=L[1],c=L[2], q;
        q = floordiv(y,c); x -= q*b; y -= q*c;
        q = floordiv(x,a); x -= q*a;
        return (int)(x + a*y);
    }
}

static int cmp2(const void*p,const void*q){ const int*a=p,*b=q; if(a[0]!=b[0]) return a[0]-b[0]; return a[1]-b[1]; }

static void build_and_check_graph(void){
    int *G = malloc(sizeof(int)*2*m), cnt=0;
    long a=L[0], c=L[2], f = (DIM==3)?L[5]:1;
    for (long z=0; z<f; z++) for (long y=0;y<c;y++) for (long x=0;x<a;x++){
        int s = site_of(x,y,z);
        if (s != (int)(x + a*(y + c*z))) die("numbering self-check failed");
        for (int i=0;i<DIM;i++){
            int t = site_of(x+(i==0), y+(i==1), z+(i==2));
            if (t==s) die("loop edge: lattice contains a unit vector");
            G[2*cnt] = s<t?s:t; G[2*cnt+1] = s<t?t:s; cnt++;
        }
    }
    if (cnt != m) die("edge count mismatch");
    int *P = malloc(sizeof(int)*2*m);
    for (int i=0;i<m;i++){ int u=EU[i],v=EV[i]; if(u==v) die("plan has loop");
        P[2*i]=u<v?u:v; P[2*i+1]=u<v?v:u; }
    qsort(G,m,2*sizeof(int),cmp2); qsort(P,m,2*sizeof(int),cmp2);
    if (memcmp(G,P,sizeof(int)*2*m)) die("plan edge multiset != graph edges");
    free(G); free(P);
}

/* ---------- sweep ---------- */
typedef struct { int amin,amax,bmin,bmax; } Dom;
static Dom *dom;
static inline int LO(int s,int r){ int x = DIM + dom[s].bmin - (2*DIM - r); return x>dom[s].amin?x:dom[s].amin; }
static inline int HI(int s,int r){ int x = dom[s].amax + r; int y = DIM + dom[s].bmax; return x<y?x:y; }

static size_t peak_elems = 0;
static u64 *BUF = NULL; static size_t BUFN = 0;   /* one buffer; old/new arrays alternate ends */
static int NTHR = 4;

/* one run: fixed alpha on A, beta on B; returns final array (length 2^(n-nB)) */
static u64 *sweep(const u64 *V, u64 M, int is2_64, u64 alpha, u64 beta){
    int *r = calloc(n, sizeof(int));
    for (int s=0;s<n;s++){ dom[s].amin=0; dom[s].amax=1; dom[s].bmin=0; dom[s].bmax=1; }
    for (int i=0;i<nA;i++){ int bit=(alpha>>i)&1; dom[Aset[i]].amin=dom[Aset[i]].amax=bit; }
    for (int i=0;i<nB;i++){ int bit=(beta>>i)&1;  dom[Bset[i]].bmin=dom[Bset[i]].bmax=bit; }
    /* axis position of site s: pos = n-1-s (site n-1 fastest) */
    int *R = malloc(sizeof(int)*n);       /* radix by position */
    size_t size = 1;
    for (int p=0;p<n;p++){ int s=n-1-p; R[p] = HI(s,0)-LO(s,0)+1; if (R[p] <= 0) die("empty domain"); size *= R[p]; }
    /* simulate sizes to find max(old+new) */
    size_t need = size;
    {
        int *rr = calloc(n,sizeof(int)); size_t sz=size;
        for (int t=0;t<m;t++){
            int ss[2]={EU[t],EV[t]};
            size_t ns = sz;
            for (int k=0;k<2;k++){ int s_=ss[k]; ns /= (size_t)(HI(s_,rr[s_])-LO(s_,rr[s_])+1); rr[s_]++; ns *= (size_t)(HI(s_,rr[s_])-LO(s_,rr[s_])+1); }
            if (sz+ns > need) need = sz+ns;
            sz = ns;
        }
        free(rr);
    }
    if (need > BUFN){ free(BUF); BUF = malloc(sizeof(u64)*need); if(!BUF) die("oom buffer"); BUFN = need; }
    if (need > peak_elems) peak_elems = need;
    int side = 0;           /* 0: cur at start of BUF, 1: cur at end */
    u64 *cur = BUF;
    /* initial fill: digit for site s = a_s - amin */
    {
        u64 freeMask = 0;   /* bits of V index (bit n-1-s for site s) that are free */
        u64 fixedBits = 0;
        for (int s=0;s<n;s++){ if (dom[s].amin==dom[s].amax){ if(dom[s].amin) fixedBits |= 1ULL<<(n-1-s);} else freeMask |= 1ULL<<(n-1-s); }
        /* array index j (positions with radix 2 in order of position) -> V index via deposit */
        #pragma omp parallel for schedule(static)
        for (size_t j=0;j<size;j++){
            u64 idx = fixedBits, jj=j, mk=freeMask;
            while (mk){ u64 low = mk & -mk; if (jj&1) idx |= low; jj>>=1; mk ^= low; }
            u64 x = V[idx]; if (!is2_64) x %= M; cur[j] = x;
        }
    }
    for (int t=0;t<m;t++){
        int su=EU[t], sv=EV[t];
        int pu=n-1-su, pv=n-1-sv;
        int s1,s2,p1,p2;
        if (pu<pv){ p1=pu;p2=pv;s1=su;s2=sv;} else {p1=pv;p2=pu;s1=sv;s2=su;}
        size_t S1=1,Rm=1,H=1;
        for (int p=0;p<p1;p++) S1*=R[p];
        for (int p=p1+1;p<p2;p++) Rm*=R[p];
        for (int p=p2+1;p<n;p++) H*=R[p];
        int lo1o=LO(s1,r[s1]), lo2o=LO(s2,r[s2]);
        int R1=R[p1], R2=R[p2];
        int lo1n=LO(s1,r[s1]+1), hi1n=HI(s1,r[s1]+1), lo2n=LO(s2,r[s2]+1), hi2n=HI(s2,r[s2]+1);
        int R1n=hi1n-lo1n+1, R2n=hi2n-lo2n+1;
        if (R1n<=0 || R2n<=0) die("empty domain in sweep");
        size_t nsize = S1*(size_t)R1n*Rm*(size_t)R2n*H;
        if (size + nsize > BUFN) die("buffer simulation mismatch");
        u64 *nw = side==0 ? BUF + (BUFN - nsize) : BUF;
        size_t outer = H*Rm;      /* free axes (h, mm); S1 is the contiguous inner axis */
        int nloc = R1n*R2n;
        long *offN = malloc(sizeof(long)*nloc), *offA = malloc(sizeof(long)*nloc), *offB = malloc(sizeof(long)*nloc);
        for (int d2n=0; d2n<R2n; d2n++) for (int d1n=0; d1n<R1n; d1n++){
            int k1=d1n+lo1n, k2=d2n+lo2n;
            int a1=k1-lo1o, a2=k2-1-lo2o;    /* s1 -> s2 : s2 gains an in-edge */
            int b1=k1-1-lo1o, b2=k2-lo2o;    /* s2 -> s1 : s1 gains an in-edge */
            int c = d2n*R1n+d1n;
            offN[c] = ((long)d2n*Rm*R1n + d1n)*(long)S1;
            offA[c] = (a1>=0&&a1<R1&&a2>=0&&a2<R2) ? ((long)a2*Rm*R1 + a1)*(long)S1 : -1;
            offB[c] = (b1>=0&&b1<R1&&b2>=0&&b2<R2) ? ((long)b2*Rm*R1 + b1)*(long)S1 : -1;
        }
        size_t sHn = (size_t)R2n*Rm*R1n*S1, sMn = (size_t)R1n*S1;
        size_t sHo = (size_t)R2*Rm*R1*S1,  sMo = (size_t)R1*S1;
        if (outer >= (size_t)(8*NTHR)){
            #pragma omp parallel
            {
                int th = omp_get_thread_num(), nth = omp_get_num_threads();
                size_t o0 = outer*th/nth, o1 = outer*(th+1)/nth;
                if (o0 < o1){
                    size_t h = o0 / Rm, mm = o0 % Rm;
                    /* row formulation: for fixed (h, d2n, mm) the new block of X = R1n*S1 entries is
                       contiguous; source A (s1->s2) is old row a2 = k2-1-lo2o shifted by delta*S1,
                       source B (s2->s1) is old row b2 = k2-lo2o shifted by (delta-1)*S1. */
                    const long X = (long)R1n*S1, delta = (long)lo1n - lo1o;
                    long xa0 = (delta<0? -delta:0)*(long)S1, xa1 = ((long)R1n < R1-delta ? (long)R1n : R1-delta)*(long)S1;
                    long xb0 = (delta-1<0? -(delta-1):0)*(long)S1, xb1 = ((long)R1n < R1-delta+1 ? (long)R1n : R1-delta+1)*(long)S1;
                    if (xa1 < xa0) xa1 = xa0;
                    if (xb1 < xb0) xb1 = xb0;
                    const long shA = delta*(long)S1, shB = (delta-1)*(long)S1;
                    const size_t rowN = (size_t)Rm*R1n*S1, rowO = (size_t)Rm*R1*S1;
                    for (size_t o=o0; o<o1; o++){
                        for (int d2n=0; d2n<R2n; d2n++){
                            int k2 = d2n + lo2n, a2 = k2-1-lo2o, b2 = k2-lo2o;
                            u64 *dst = nw + h*sHn + d2n*rowN + mm*sMn;
                            const u64 *base = cur + h*sHo + mm*sMo;
                            long x;
                            if (a2>=0 && a2<R2){
                                const u64 *A = base + a2*rowO + shA;
                                for (x=0; x<xa0; x++) dst[x]=0;
                                for (x=xa0; x<xa1; x++) dst[x]=A[x];
                                for (x=xa1; x<X; x++) dst[x]=0;
                            } else for (x=0; x<X; x++) dst[x]=0;
                            if (b2>=0 && b2<R2){
                                const u64 *B = base + b2*rowO + shB;
                                if (is2_64) for (x=xb0; x<xb1; x++) dst[x]+=B[x];
                                else for (x=xb0; x<xb1; x++){ u64 y=dst[x]+B[x]; dst[x]= y>=M? y-M : y; }
                            }
                        }
                        if (++mm == Rm){ mm=0; h++; }
                    }
                }
            }
        } else {
            for (size_t o=0;o<outer;o++){
                size_t h = o / Rm, mm = o % Rm;
                u64 *db = nw + h*sHn + mm*sMn;
                const u64 *sb = cur + h*sHo + mm*sMo;
                for (int c=0;c<nloc;c++){
                    u64 *dst = db + offN[c];
                    long oa=offA[c], ob=offB[c];
                    const u64 *A = oa>=0? sb+oa : NULL, *B = ob>=0? sb+ob : NULL;
                    #pragma omp parallel for schedule(static)
                    for (size_t l=0;l<S1;l++){
                        u64 x = (A?A[l]:0) + (B?B[l]:0);
                        if (!is2_64 && x>=M) x-=M;
                        dst[l]=x;
                    }
                }
            }
        }
        free(offN);
        free(offA); free(offB);
        if (getenv("PROGB_VERBOSE")) fprintf(stderr,"step %d: S1=%zu Rm=%zu H=%zu outer=%zu nsize=%zu t=%.3f\n", t, S1, Rm, H, outer, nsize, now());
        cur=nw; size=nsize; side ^= 1;
        R[p1]=R1n; R[p2]=R2n; r[s1]++; r[s2]++;
    }
    for (int s=0;s<n;s++) if (r[s]!=2*DIM) die("site not saturated");
    free(r); free(R);
    return cur;    /* digit for site s = b_s - bmin, positions as before */
}

static int parse_plan(const char*fn){
    FILE*F=fopen(fn,"r"); if(!F) die("cannot open plan");
    if (fscanf(F,"%d",&DIM)!=1) die("plan: dim");
    int nl = DIM==3?6:3;
    for (int i=0;i<nl;i++) if (fscanf(F,"%ld",&L[i])!=1) die("plan: lattice");
    if (fscanf(F,"%d %d",&n,&m)!=2) die("plan: n m");
    long nn = DIM==3? L[0]*L[2]*L[5] : L[0]*L[2];
    if (nn!=n || m!=DIM*n) die("plan: n/m inconsistent with lattice");
    if (DIM==3){ if(!(0<=L[1]&&L[1]<L[0]&&0<=L[3]&&L[3]<L[0]&&0<=L[4]&&L[4]<L[2])) die("not HNF"); }
    else { if(!(0<=L[1]&&L[1]<L[0])) die("not HNF"); }
    EU=malloc(sizeof(int)*m); EV=malloc(sizeof(int)*m);
    for (int i=0;i<m;i++) if (fscanf(F,"%d %d",&EU[i],&EV[i])!=2) die("plan: edge");
    char tag[4];
    if (fscanf(F,"%3s %d",tag,&nA)!=2 || tag[0]!='A') die("plan: A");
    Aset=malloc(sizeof(int)*(nA+1)); for(int i=0;i<nA;i++) if(fscanf(F,"%d",&Aset[i])!=1) die("plan: A list");
    if (fscanf(F,"%3s %d",tag,&nB)!=2 || tag[0]!='B') die("plan: B");
    Bset=malloc(sizeof(int)*(nB+1)); for(int i=0;i<nB;i++) if(fscanf(F,"%d",&Bset[i])!=1) die("plan: B list");
    fclose(F);
    return 0;
}

/* 256-bit helpers: X = c0 + 2^64*Y (Y < 2^124), times v (64-bit) -> 4 limbs */
static void mul_xv(u64 c0, u128 Y, u64 v, u64 out[4]){
    u128 t = (u128)c0 * v; out[0]=(u64)t; u128 carry = t>>64;
    u128 t1 = (u128)(u64)Y * v + carry; out[1]=(u64)t1; carry = t1>>64;
    u128 t2 = (u128)(u64)(Y>>64) * v + carry; out[2]=(u64)t2; out[3]=(u64)(t2>>64);
}
static int cmp4(const u64 a[4], const u64 b[4]){ for(int i=3;i>=0;i--){ if(a[i]!=b[i]) return a[i]<b[i]?-1:1;} return 0; }
static u64 mulmod(u64 a,u64 b,u64 p){ return (u64)((u128)a*b % p); }
static u64 powmod(u64 a,u64 e,u64 p){ u64 r=1; a%=p; while(e){ if(e&1) r=mulmod(r,a,p); a=mulmod(a,a,p); e>>=1;} return r; }

int main(int argc, char**argv){
    if (argc<4){ fprintf(stderr,"usage: progB plan.txt V.u64 out.txt [--dump file] [--threads k]\n"); return 2; }
    const char *dumpfn=NULL;
    for (int i=4;i<argc;i++){ if(!strcmp(argv[i],"--dump")&&i+1<argc) dumpfn=argv[++i];
        else if(!strcmp(argv[i],"--threads")&&i+1<argc) NTHR=atoi(argv[++i]); }
    omp_set_num_threads(NTHR);
    omp_set_max_active_levels(2);
    double t0=now();
    parse_plan(argv[1]);
    if (n>40) die("n too large");
    build_and_check_graph();
    size_t N = (size_t)1<<n;
    u64 *V = malloc(sizeof(u64)*N); if(!V) die("oom V");
    FILE*F=fopen(argv[2],"rb"); if(!F) die("cannot open vector");
    if (fread(V,sizeof(u64),N,F)!=N) die("vector file too short");
    { char extra; if (fread(&extra,1,1,F)==1) die("vector file too long"); }
    fclose(F);
    u64 maxV=0; for (size_t i=0;i<N;i++){ if(V[i]==0) die("vector has a zero entry"); if(V[i]>maxV) maxV=V[i]; }
    /* Bound (Shearer's lemma, each edge lies in exactly two stars):
       sum_a T(a,b) <= #orientations with indeg_s in {d-1+b_s, d+b_s} <= Q^(n/2),
       Q = C(2d,d-1)+C(2d,d) (35 for d=3, 10 for d=2).  So (TV)(b) <= maxV * Q^(n/2).
       Two moduli (2^64 * PR2 ~ 2^127) suffice if that is < 2^64*PR2, else use three (~2^188).
       finalize.py re-checks this inequality exactly with big integers. */
    int Q = DIM==3 ? 35 : 10;
    long double lb = 0.5L*n*log2l((long double)Q) + log2l((long double)maxV);
    int nmods = (lb < 64.0L + log2l((long double)PR2) - 0.01L) ? 2 : 3;
    if (getenv("PROGB_ITER")) nmods = 1;
    if (getenv("PROGB_FORCE3")) nmods = 3;     /* testing the 3-modulus path */
    if (lb > 64.0L + log2l((long double)PR2) + log2l((long double)PR1) - 0.01L) die("bound check failed: modulus product too small");
    dom = malloc(sizeof(Dom)*n);
    u64 mods[3] = {0, PR2, PR1};
    u64 *res[3] = {NULL,NULL,NULL};
    for (int mi=0; mi<nmods; mi++){
        res[mi] = calloc(N, sizeof(u64)); if(!res[mi]) die("oom res");
        u64 M = mods[mi]; int is64 = (mi==0);
        long benchruns = getenv("PROGB_BENCH_RUNS") ? atol(getenv("PROGB_BENCH_RUNS")) : -1, runsdone = 0;
        for (u64 al=0; al < (1ULL<<nA); al++) for (u64 be=0; be < (1ULL<<nB); be++){
            if (benchruns >= 0 && runsdone++ == benchruns){   /* benchmarking only: time a few runs and stop */
                fprintf(stderr,"progB: BENCH %ld of %llu runs of modulus 0 took %.1fs\n", benchruns, 1ULL<<(nA+nB), now()-t0);
                exit(3);
            }
            u64 *out = sweep(V, M, is64, al, be);
            /* scatter: positions p of non-B sites in order; digit = b - bmin = b (B sites radix 1) */
            u64 freeMask=0, fixedBits=0;
            for (int s=0;s<n;s++){ int isB=0; for(int i=0;i<nB;i++) if(Bset[i]==s){isB=1; if((be>>i)&1) fixedBits|=1ULL<<(n-1-s);} if(!isB) freeMask|=1ULL<<(n-1-s); }
            size_t osz = (size_t)1<<(n-nB);
            u64 *rr = res[mi];
            #pragma omp parallel for schedule(static)
            for (size_t j=0;j<osz;j++){
                u64 idx=fixedBits, jj=j, mk=freeMask;
                while (mk){ u64 low=mk&-mk; if(jj&1) idx|=low; jj>>=1; mk^=low; }
                if (is64) rr[idx] += out[j]; else { u64 x = rr[idx]+out[j]; rr[idx] = x>=M? x-M : x; }
            }
        }
        fprintf(stderr,"progB: modulus %d done at %.1fs\n", mi, now()-t0);
    }
    if (getenv("PROGB_ITER")){   /* lead's iteration mode: modulus 2^64 only, raw dump, no checks */
        FILE *D1=fopen(dumpfn,"wb"); fwrite(res[0],8,N,D1); fclose(D1); return 0; }
    /* Garner: X = c0 + 2^64*(c1 + PR2*c2), c0 = X mod 2^64, c1 mod PR2, c2 mod PR1 */
    u64 inv0_2 = powmod((u64)((((u128)1)<<64) % PR2), PR2-2, PR2);
    u64 inv0_1 = powmod((u64)((((u128)1)<<64) % PR1), PR1-2, PR1);
    u64 inv2_1 = powmod(PR2 % PR1, PR1-2, PR1);
    int best[64]; u64 bc0[64]; u128 bY[64]; long long cnt[64]; int hav[64];
    for (int p=0;p<=n;p++){ hav[p]=0; cnt[p]=0; }
    FILE *D = dumpfn? fopen(dumpfn,"wb") : NULL;
    long long zeros=0;
    for (size_t b=0;b<N;b++){
        u64 c0=res[0][b];
        u64 c1 = mulmod((res[1][b] + PR2 - (c0%PR2))%PR2, inv0_2, PR2);
        u64 c2 = 0;
        if (nmods==3){
            u64 t = mulmod((res[2][b] + PR1 - (c0%PR1))%PR1, inv0_1, PR1);
            c2 = mulmod((t + PR1 - (c1%PR1))%PR1, inv2_1, PR1);
        }
        u128 Y = (u128)c1 + (u128)PR2*c2;
        if (D){ u64 w[3]={c0,(u64)Y,(u64)(Y>>64)}; fwrite(w,8,3,D); }
        if (c0==0 && Y==0) zeros++;
        int p = __builtin_popcountll(b); cnt[p]++;
        if (!hav[p]){ hav[p]=1; best[p]=(int)b; bc0[p]=c0; bY[p]=Y; continue; }
        /* compare X/V(b) > Xbest/V(best) <=> X*V(best) > Xbest*V(b) */
        u64 l[4], rgt[4];
        mul_xv(c0,Y,V[best[p]],l); mul_xv(bc0[p],bY[p],V[b],rgt);
        if (cmp4(l,rgt)>0){ best[p]=(int)b; bc0[p]=c0; bY[p]=Y; }
    }
    if (D) fclose(D);
    struct rusage ru; getrusage(RUSAGE_SELF,&ru);
    FILE*O=fopen(argv[3],"w"); if(!O) die("cannot write out");
    fprintf(O,"# progB raw output\nn %d dim %d\n", n, DIM);
    fprintf(O,"lattice"); for(int i=0;i<(DIM==3?6:3);i++) fprintf(O," %ld",L[i]); fprintf(O,"\n");
    fprintf(O,"splitA %d splitB %d\n", nA, nB);
    fprintf(O,"zero_entries %lld\n", zeros);
    fprintf(O,"moduli %d maxV %llu Q %d\n", nmods, (unsigned long long)maxV, Q);
    for (int p=0;p<=n;p++){
        if (!hav[p]) continue;
        /* print X as hex of (Yhi Ylo c0) */
        fprintf(O,"sector %d count %lld argmax %d X_hex %016llx%016llx%016llx V %llu\n", p, cnt[p], best[p],
            (unsigned long long)(u64)(bY[p]>>64),(unsigned long long)(u64)bY[p],(unsigned long long)bc0[p],(unsigned long long)V[best[p]]);
    }
    fprintf(O,"runtime_s %.2f\npeak_rss_kb %ld\npeak_state_elems %zu\nthreads %d\n", now()-t0, ru.ru_maxrss, peak_elems, NTHR);
    fclose(O);
    fprintf(stderr,"progB: done %.1fs, maxrss %ld MB\n", now()-t0, ru.ru_maxrss/1024);
    return 0;
}
