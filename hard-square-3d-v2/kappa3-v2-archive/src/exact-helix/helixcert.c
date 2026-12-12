/*
 * helixcert.c -- exact Collatz-Wielandt certificate for the helical diagonal tube.
 *
 * Independent checker; written from the statement (lattice + file format) only,
 * reusing the elimination idea of ../exact-mod/ringcert.c, not the lead's programs.
 *
 * Geometry (derived in README.md).  Gamma = <(a,a,0), (-c,-c,B)>, B even.
 *   E layer (v = x-y = 0): site (i,i,z) = line i (mod a), height z in [0,B).
 *   O layer (v = 1):       site (j+1,j,z) = line j, height z.
 *   Inside a layer: z-edges (line i,z)-(line i,z+1), z<B-1, and the helical edge
 *   (line i, B-1)-(line i+c mod a, 0), because (i,i,B) = (i+c,i+c,0) mod Gamma.
 *   E line i touches O lines i and i-1 at the same height.
 * A layer state is (m_0..m_{a-1}), m_i a B-bit mask with no two adjacent bits
 * (non-cyclic), P = F_{B+2} masks, index = sum_i rank(m_i) P^i.  The state is
 * valid iff no i has bit B-1 of m_i and bit 0 of m_{(i+c) mod a}.
 *   M(s,t) = [s,t valid] prod_i [m_i(s) & m_i(t) = 0][m_i(s) & m_{i-1}(t) = 0].
 *
 * Exact arithmetic.  Every float32 v_s is m*2^e (m integer); V_s = v_s 2^K is an
 * integer for K = max(-e - ctz m) (exact mode) or V_s = ceil(v_s 2^k) (--round k;
 * any positive vector gives a valid Collatz-Wielandt bound, the bound is then
 * for this integer vector, not for v).  All sums are of nonnegative integers in
 * unsigned __int128; partial sums in pass 1 are <= sum V, in pass 2 <= sum Y,
 * both computed with overflow checks and required < 2^127.
 * Ratios are compared exactly (192-bit cross products); K^{2N} >= R is decided
 * with a small bignum.
 *
 * Modes
 *   helixcert cert  a B c vec.f32 [--round k] [--K 1.4409979413 ...] [--ties]
 *   helixcert apply a B c vec.u64 out.u128     W = M M^T V (zero on invalid)
 *   helixcert power a B c iters out.f32        integer power iteration (tests)
 *   helixcert estimate a B c                   memory / work estimate
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <time.h>

typedef unsigned __int128 u128;
#define MAXP 1600

static int a, B, cc, P, N2;            /* N2 = 2N = 2aB */
static int S[MAXP];
static uint64_t Lp[24];
static unsigned char *cmpt;            /* cmpt[p*P+q] = (S[p]&S[q])==0 */
static int *Kl, *Ks;                   /* K(p,y) = {x: c(x,y) c(x,p)} = Kl[Ks[p*P+y] .. Ks[p*P+y+1]) */
static int *Al, *As;                   /* A(b) = {x: c(x,b)} */
static uint8_t *validbm;               /* bit per state */
static uint64_t n;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void die(const char *m) { fprintf(stderr, "ERROR: %s\n", m); exit(2); }

static void setup(void) {
    P = 0;
    for (int m = 0; m < (1 << B); m++) if ((m & (m >> 1)) == 0) { if (P >= MAXP) die("P too large"); S[P++] = m; }
    Lp[0] = 1;
    for (int j = 1; j < 24; j++) Lp[j] = (Lp[j - 1] > UINT64_MAX / P) ? 0 : Lp[j - 1] * P;
    if (Lp[a] == 0) die("P^a overflows");
    n = Lp[a];
    cmpt = malloc((size_t)P * P);
    for (int p = 0; p < P; p++) for (int q = 0; q < P; q++) cmpt[p * P + q] = (S[p] & S[q]) == 0;
    long tot = 0;
    for (int p = 0; p < P; p++) for (int y = 0; y < P; y++) for (int x = 0; x < P; x++)
        tot += cmpt[x * P + y] && cmpt[x * P + p];
    Kl = malloc(sizeof(int) * (tot + 1)); Ks = malloc(sizeof(int) * ((size_t)P * P + 1));
    long k = 0;
    for (int p = 0; p < P; p++) for (int y = 0; y < P; y++) {
        Ks[p * P + y] = (int)k;
        for (int x = 0; x < P; x++) if (cmpt[x * P + y] && cmpt[x * P + p]) Kl[k++] = x;
    }
    Ks[P * P] = (int)k;
    Al = malloc(sizeof(int) * P * P); As = malloc(sizeof(int) * (P + 1));
    k = 0;
    for (int b = 0; b < P; b++) { As[b] = (int)k; for (int x = 0; x < P; x++) if (cmpt[x * P + b]) Al[k++] = x; }
    As[P] = (int)k;
    /* validity bitmap */
    validbm = calloc((n + 7) / 8, 1);
    if (!validbm) die("oom bitmap");
    int top = 1 << (B - 1);
    #pragma omp parallel for schedule(static)
    for (uint64_t blk = 0; blk < (n + 7) / 8; blk++) {
        uint8_t byte = 0;
        for (int t = 0; t < 8; t++) {
            uint64_t idx = blk * 8 + t;
            if (idx >= n) break;
            int r[24]; uint64_t q = idx;
            for (int i = 0; i < a; i++) { r[i] = (int)(q % P); q /= P; }
            int ok = 1;
            for (int i = 0; i < a && ok; i++)
                if ((S[r[i]] & top) && (S[r[(i + cc) % a]] & 1)) ok = 0;
            if (ok) byte |= (uint8_t)(1u << t);
        }
        validbm[blk] = byte;
    }
}
static inline int isvalid(uint64_t i) { return (validbm[i >> 3] >> (i & 7)) & 1; }

/* ---------------- input sources ---------------- */
static const uint32_t *Vbits = NULL;   /* float32 bits */
static int Kshift = 0, roundup = 0;
static const uint64_t *V64 = NULL;     /* integer vector (apply/power) */
static uint64_t *Ylo = NULL, *Yhi = NULL;   /* Y = Ylo + 2^64 Yhi; Yhi16 used instead when sum V < 2^80 */
static uint16_t *Yhi16 = NULL;
static int srcY = 0;

static inline uint64_t conv(uint32_t bits) {
    uint32_t E = (bits >> 23) & 255, m = bits & 0x7fffff;
    if ((bits & 0x7fffffff) == 0) return 0;
    int e;
    if (E == 0) e = -149; else { m |= 0x800000; e = (int)E - 150; }
    int sh = e + Kshift;
    if (sh >= 0) return (uint64_t)m << sh;
    if (!roundup) return m >> -sh;                /* exact mode: low bits are zero (checked in main) */
    if (-sh >= 32) return 1;
    return ((uint64_t)m + ((1ull << -sh) - 1)) >> -sh;
}
static inline uint64_t getV(uint64_t idx) {      /* the input vector, whatever srcY says */
    if (V64) return V64[idx];
    return conv(Vbits[idx]);
}
static inline u128 getF(uint64_t idx) {
    if (srcY) return Yhi ? (((u128)Yhi[idx] << 64) | Ylo[idx]) : Yhi16 ? (((u128)Yhi16[idx] << 64) | Ylo[idx]) : (u128)Ylo[idx];
    if (V64) return V64[idx];
    return conv(Vbits[idx]);
}

/* ---------------- ring elimination ----------------
 * G(y) = sum_x F(x) prod_{j=0}^{a-1} c(x_j,y_j) c(x_j,y_{j-1})  (indices mod a),
 * x,y in routine coordinates; F's routine coordinate j has memory stride st[j].
 * For each b = y_{a-1} the callback receives the slice over (y_0..y_{a-2}).
 * Order: fix b, then x_{a-1} = xl in A(b); eliminate x_0 -> y_0 (kernel K(b,y_0)),
 * x_k -> y_k (kernel K(y_{k-1},y_k)) for k = 1..a-2, add H*[c(xl,y_{a-2})].   */
typedef void (*slice_cb)(int b, const u128 *G, const uint64_t *st);

/* one (b, xl) term, single-threaded: H scratch P^{a-1}, tmp scratch P^{a-2},
   result added into G */
static void ring_pair(const uint64_t *st, int b, int xl, u128 *H, u128 *tmp, u128 *G) {
    uint64_t m1 = Lp[a - 1], m2 = Lp[a - 2];
    /* step 0: H[y0 + P*(x1..x_{a-2})] = sum_{x0 in K(b,y0)} F(x0, x1.., x_{a-2}, xl) */
    {
        u128 f[MAXP];
        uint64_t digit[24] = {0}, base = (uint64_t)xl * st[a - 1];
        for (uint64_t hi = 0; hi < m2; hi++) {
            for (int i = As[b]; i < As[b + 1]; i++) { int x = Al[i]; f[x] = getF(base + (uint64_t)x * st[0]); }
            u128 *out = H + hi * P;
            for (int y = 0; y < P; y++) {
                u128 s = 0;
                for (int t = Ks[b * P + y]; t < Ks[b * P + y + 1]; t++) s += f[Kl[t]];
                out[y] = s;
            }
            /* odometer over x_1..x_{a-2} */
            for (int j = 1; j <= a - 2; j++) {
                base += st[j];
                if (++digit[j] < (uint64_t)P) break;
                base -= (uint64_t)P * st[j]; digit[j] = 0;
            }
        }
    }
    /* steps k = 1..a-2: slot k goes x_k -> y_k with kernel K(y_{k-1}, y_k) */
    for (int k = 1; k <= a - 2; k++) {
        uint64_t inner = Lp[k - 1], nhi = Lp[a - 2 - k];
        for (uint64_t hi = 0; hi < nhi; hi++) for (int p = 0; p < P; p++) {
            uint64_t base = hi * Lp[k + 1] + (uint64_t)p * inner;
            for (int i = As[p]; i < As[p + 1]; i++) {
                int x = Al[i];
                memcpy(tmp + (uint64_t)x * inner, H + base + (uint64_t)x * Lp[k], sizeof(u128) * inner);
            }
            for (int y = 0; y < P; y++) {
                u128 *out = H + base + (uint64_t)y * Lp[k];
                int t0 = Ks[p * P + y], t1 = Ks[p * P + y + 1];
                if (inner == 1) {
                    u128 s = 0;
                    for (int t = t0; t < t1; t++) s += tmp[Kl[t]];
                    out[0] = s;
                    continue;
                }
                if (t0 == t1) { memset(out, 0, sizeof(u128) * inner); continue; }
                memcpy(out, tmp + (uint64_t)Kl[t0] * inner, sizeof(u128) * inner);
                for (int t = t0 + 1; t < t1; t++) {
                    const u128 *src = tmp + (uint64_t)Kl[t] * inner;
                    for (uint64_t i = 0; i < inner; i++) out[i] += src[i];
                }
            }
        }
    }
    /* last factor c(xl, y_{a-2}); y_{a-2} is the top slot (stride m2) */
    const unsigned char *row = cmpt + (size_t)xl * P;
    for (int p = 0; p < P; p++) if (row[p]) {
        u128 *g = G + (uint64_t)p * m2; const u128 *h = H + (uint64_t)p * m2;
        for (uint64_t i = 0; i < m2; i++) g[i] += h[i];
    }
    (void)m1;
}

/* threads split the x_{a-1} values of each b; each has its own H, tmp, G */
static void ring(const uint64_t *st, slice_cb cb) {
    uint64_t m1 = Lp[a - 1];
    int T = omp_get_max_threads();
    u128 *G = malloc(sizeof(u128) * m1);
    u128 **Ht = malloc(sizeof(u128 *) * T), **Gt = malloc(sizeof(u128 *) * T), **Tt = malloc(sizeof(u128 *) * T);
    for (int i = 0; i < T; i++) {
        Ht[i] = malloc(sizeof(u128) * m1); Gt[i] = malloc(sizeof(u128) * m1);
        Tt[i] = malloc(sizeof(u128) * (a >= 3 ? Lp[a - 2] : 1) * 1);   /* tmp: P * inner <= P^{a-2} */
        if (!Ht[i] || !Gt[i] || !Tt[i]) die("oom ring scratch");
    }
    if (!G) die("oom ring G");
    for (int b = 0; b < P; b++) {
        int na = As[b + 1] - As[b];
        int used = na < T ? na : T;
        #pragma omp parallel num_threads(used)
        {
            int id = omp_get_thread_num();
            memset(Gt[id], 0, sizeof(u128) * m1);
            #pragma omp for schedule(dynamic, 1)
            for (int ai = 0; ai < na; ai++) ring_pair(st, b, Al[As[b] + ai], Ht[id], Tt[id], Gt[id]);
        }
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < m1; i++) {
            u128 s = 0;
            for (int id = 0; id < used; id++) s += Gt[id][i];
            G[i] = s;
        }
        cb(b, G, st);
    }
    for (int i = 0; i < T; i++) { free(Ht[i]); free(Gt[i]); free(Tt[i]); }
    free(Ht); free(Gt); free(Tt); free(G);
}

static inline uint64_t target(const uint64_t *st, int b, uint64_t idx) {
    uint64_t m = (uint64_t)b * st[a - 1];
    for (int j = 0; j <= a - 2; j++) { m += (idx % P) * st[j]; idx /= P; }
    return m;
}

/* ---------------- pass callbacks ---------------- */
static void cb_storeY(int b, const u128 *G, const uint64_t *st) {
    #pragma omp parallel for schedule(static)
    for (uint64_t i = 0; i < Lp[a - 1]; i++) {
        uint64_t t = target(st, b, i);
        u128 g = isvalid(t) ? G[i] : 0;           /* only valid O-states exist */
        Ylo[t] = (uint64_t)g;
        if (Yhi) Yhi[t] = (uint64_t)(g >> 64);
        else if (Yhi16) { if (g >> 80) die("Y entry >= 2^80 with 16-bit hi array"); Yhi16[t] = (uint16_t)(g >> 64); }
        else if (g >> 64) die("Y entry >= 2^64 without hi array");
    }
}

static u128 *Wfull = NULL;                     /* apply/power */
static void cb_storeW(int b, const u128 *G, const uint64_t *st) {
    #pragma omp parallel for schedule(static)
    for (uint64_t i = 0; i < Lp[a - 1]; i++) { uint64_t t = target(st, b, i); Wfull[t] = isvalid(t) ? G[i] : 0; }
}

/* exact compare W1/V1 ? W2/V2 : returns sign of W1*V2 - W2*V1 */
static void mul128x64(u128 w, uint64_t v, uint64_t r[3]) {
    u128 lo = (u128)(uint64_t)w * v, hi = (u128)(uint64_t)(w >> 64) * v;
    r[0] = (uint64_t)lo;
    u128 mid = (lo >> 64) + (uint64_t)hi;
    r[1] = (uint64_t)mid;
    r[2] = (uint64_t)((mid >> 64) + (hi >> 64));
}
static int cmpfrac(u128 W1, uint64_t V1, u128 W2, uint64_t V2) {
    uint64_t x[3], y[3];
    mul128x64(W1, V2, x); mul128x64(W2, V1, y);
    for (int i = 2; i >= 0; i--) { if (x[i] != y[i]) return x[i] > y[i] ? 1 : -1; }
    return 0;
}

static u128 bestW = 0; static uint64_t bestV = 1, bestIdx = UINT64_MAX, nties = 0, nvalid = 0;
static u128 minW = 1; static uint64_t minV = 0, minIdx = UINT64_MAX;   /* min ratio (lower bound on lambda) */
static void consider(u128 W, uint64_t V, uint64_t idx) {
    int s = cmpfrac(W, V, bestW, bestV);
    if (bestIdx == UINT64_MAX || s > 0) { bestW = W; bestV = V; bestIdx = idx; nties = 1; }
    else if (s == 0) { nties++; if (idx < bestIdx) bestIdx = idx; }
    if (minIdx == UINT64_MAX || cmpfrac(W, V, minW, minV) < 0) { minW = W; minV = V; minIdx = idx; }
}
static void cb_ratio(int b, const u128 *G, const uint64_t *st) {
    int T = omp_get_max_threads();
    u128 bw[256], mw[256]; uint64_t bv[256], bi[256], mv[256], mi[256], cnt[256];
    #pragma omp parallel
    {
        int id = omp_get_thread_num();
        u128 BW = 0, MW = 1; uint64_t BV = 1, BI = UINT64_MAX, MV = 0, MI = UINT64_MAX, C = 0;
        double bd = -1, md = 1e300;
        #pragma omp for schedule(static)
        for (uint64_t i = 0; i < Lp[a - 1]; i++) {
            uint64_t t = target(st, b, i);
            if (!isvalid(t)) continue;
            uint64_t V = getV(t);
            u128 W = G[i];
            C++;
            double r = (double)W / (double)V;
            if (r >= bd * (1 - 1e-9)) {
                int s = (BI == UINT64_MAX) ? 1 : cmpfrac(W, V, BW, BV);
                if (s > 0 || (s == 0 && t < BI)) { BW = W; BV = V; BI = t; bd = (double)W / (double)V; }
            }
            if (r <= md * (1 + 1e-9)) {
                int s = (MI == UINT64_MAX) ? -1 : cmpfrac(W, V, MW, MV);
                if (s < 0) { MW = W; MV = V; MI = t; md = (double)W / (double)V; }
            }
        }
        bw[id] = BW; bv[id] = BV; bi[id] = BI; mw[id] = MW; mv[id] = MV; mi[id] = MI; cnt[id] = C;
    }
    for (int id = 0; id < T; id++) {
        nvalid += cnt[id];
        if (bi[id] != UINT64_MAX) {
            int s = (bestIdx == UINT64_MAX) ? 1 : cmpfrac(bw[id], bv[id], bestW, bestV);
            if (s > 0 || (s == 0 && bi[id] < bestIdx)) { bestW = bw[id]; bestV = bv[id]; bestIdx = bi[id]; }
        }
        if (mi[id] != UINT64_MAX && (minIdx == UINT64_MAX || cmpfrac(mw[id], mv[id], minW, minV) < 0)) {
            minW = mw[id]; minV = mv[id]; minIdx = mi[id];
        }
    }
}
/* second sweep to count exact ties (cheap: only compares) */
static void cb_ties(int b, const u128 *G, const uint64_t *st) {
    uint64_t c = 0;
    #pragma omp parallel for schedule(static) reduction(+:c)
    for (uint64_t i = 0; i < Lp[a - 1]; i++) {
        uint64_t t = target(st, b, i);
        if (isvalid(t) && cmpfrac(G[i], getV(t), bestW, bestV) == 0) c++;
    }
    nties += c;
}

/* ---------------- tiny bignum (base 2^32) ---------------- */
typedef struct { int n; uint32_t d[1200]; } big;
static void bset(big *x, u128 v) { x->n = 0; while (v) { x->d[x->n++] = (uint32_t)v; v >>= 32; } }
static void bmul(big *x, uint64_t m) {
    u128 carry = 0;
    for (int i = 0; i < x->n; i++) { u128 t = (u128)x->d[i] * m + carry; x->d[i] = (uint32_t)t; carry = t >> 32; }
    while (carry) { if (x->n >= 1200) die("bignum overflow"); x->d[x->n++] = (uint32_t)carry; carry >>= 32; }
}
static int bigcmp(const big *x, const big *y) {
    if (x->n != y->n) return x->n > y->n ? 1 : -1;
    for (int i = x->n - 1; i >= 0; i--) if (x->d[i] != y->d[i]) return x->d[i] > y->d[i] ? 1 : -1;
    return 0;
}
/* decide (p/10^d)^{2N} >= W/V  <=>  p^{2N} V >= W 10^{d 2N} */
static int decideK(uint64_t p, int d, u128 W, uint64_t V) {
    big L, R; bset(&L, V); bset(&R, W);
    for (int i = 0; i < N2; i++) { bmul(&L, p); for (int j = 0; j < d; j++) bmul(&R, 10); }
    return bigcmp(&L, &R) >= 0;
}
static int parseK(const char *s, uint64_t *p, int *d) {
    *p = 0; *d = 0; int seen = 0;
    for (; *s; s++) {
        if (*s == '.') { if (seen) return 0; seen = 1; continue; }
        if (*s < '0' || *s > '9') return 0;
        if (*p > (UINT64_MAX - 9) / 10) return 0;
        *p = *p * 10 + (*s - '0'); if (seen) (*d)++;
    }
    return *d <= 18;
}

static void print_u128(FILE *f, u128 x) {
    char buf[64]; int k = 0;
    if (!x) { fputc('0', f); return; }
    while (x) { buf[k++] = '0' + (int)(x % 10); x /= 10; }
    while (k) fputc(buf[--k], f);
}
static u128 gcd128(u128 x, u128 y) { while (y) { u128 t = x % y; x = y; y = t; } return x; }
static void print_state(FILE *f, uint64_t idx) {
    fprintf(f, "index %llu = lines", (unsigned long long)idx);
    for (int i = 0; i < a; i++) {
        int m = S[idx % P]; idx /= P;
        fprintf(f, " ");
        for (int z = 0; z < B; z++) fputc((m >> z) & 1 ? '1' : '0', f);
    }
    fprintf(f, " (bit z left to right, line 0 first)\n");
}

/* ---------------- main ---------------- */
static void *readfile(const char *fn, size_t elsz) {
    FILE *f = fopen(fn, "rb"); if (!f) { perror(fn); exit(2); }
    void *buf = malloc(n * elsz); if (!buf) die("oom input");
    if (fread(buf, elsz, n, f) != n) die("input shorter than P^a entries");
    char ch; if (fread(&ch, 1, 1, f) == 1) die("input longer than P^a entries");
    fclose(f); return buf;
}

static void run_passes(void (*cb2)(int, const u128 *, const uint64_t *), int hiY) {
    uint64_t st_id[24], st_rev[24];
    for (int j = 0; j < a; j++) { st_id[j] = Lp[j]; st_rev[j] = Lp[(a - j) % a]; }
    /* hiY: 0 -> Y < 2^64 (u64), 1 -> Y < 2^80 (u64 + u16), 2 -> u64 + u64; every Y entry <= sum V */
    Ylo = malloc(sizeof(uint64_t) * n);
    Yhi = hiY == 2 ? malloc(sizeof(uint64_t) * n) : NULL;
    Yhi16 = hiY == 1 ? malloc(sizeof(uint16_t) * n) : NULL;
    if (!Ylo || (hiY == 2 && !Yhi) || (hiY == 1 && !Yhi16)) die("oom Y");
    fprintf(stderr, "Y storage: %d bytes per state\n", hiY == 0 ? 8 : hiY == 1 ? 10 : 16);
    double t0 = now();
    srcY = 0; ring(st_id, cb_storeY);
    double t1 = now();
    /* sum Y with overflow check: bounds every partial sum of pass 2 */
    u128 sumY = 0; int of = 0;
    for (uint64_t i = 0; i < n; i++) { srcY = 1; u128 y = getF(i); if (__builtin_add_overflow(sumY, y, &sumY)) of = 1; }
    if (of || (sumY >> 127)) die("sum Y >= 2^127: pass 2 could overflow");
    fprintf(stderr, "pass 1 (M^T V) %.2f s; log2(sum Y) = %.2f\n", t1 - t0, log2((double)sumY));
    srcY = 1; ring(st_rev, cb2);
    fprintf(stderr, "pass 2 (M Y) %.2f s\n", now() - t1);
}

static int check_sumV(void) {   /* returns the Y storage class (see run_passes) */
    srcY = 0;                       /* sum over the input vector V */
    u128 sumV = 0; int of = 0;
    for (uint64_t i = 0; i < n; i++) if (__builtin_add_overflow(sumV, getF(i), &sumV)) of = 1;
    if (of || (sumV >> 127)) die("sum V >= 2^127");
    fprintf(stderr, "log2(sum V) = %.2f\n", log2((double)sumV));
    return (sumV >> 80) ? 2 : (sumV >> 64) ? 1 : 0;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage:\n  helixcert cert a B c vec.f32 [--round k] [--K dec]...\n"
                        "  helixcert apply a B c vec.u64 out.u128\n  helixcert power a B c iters out.f32\n"
                        "  helixcert estimate a B c\n");
        return 1;
    }
    const char *mode = argv[1];
    a = atoi(argv[2]); B = atoi(argv[3]); int craw = atoi(argv[4]);
    if (a < 2 || a > 20 || B < 2 || B > 14 || (B & 1)) die("need 2<=a<=20, B even in [2,14]");
    cc = ((craw % a) + a) % a;
    N2 = 2 * a * B;
    setup();
    long kerneltot = Ks[P * P];
    fprintf(stderr, "a=%d B=%d c=%d (c mod a = %d) P=%d states=%llu N=%d threads=%d\n",
            a, B, craw, cc, P, (unsigned long long)n, a * B, omp_get_max_threads());

    if (!strcmp(mode, "estimate")) {
        uint64_t nv = 0; for (uint64_t i = 0; i < n; i++) nv += isvalid(i);
        double pairs = As[P];
        double step0 = 0;  /* sum over (b,xl) of P^{a-2} * |pairs (x0,y0)| */
        for (int b = 0; b < P; b++) step0 += (double)(As[b + 1] - As[b]) * (Ks[b * P + P] - Ks[b * P]);
        step0 *= (double)Lp[a - 2];
        double mid = pairs * (a - 2) * (double)(a >= 3 ? Lp[a - 3] : 0) * kerneltot;
        double adds = 2 * (step0 + mid + pairs * Lp[a - 1]);
        double memY = 8.0 * n, memV = 4.0 * n, scr = 2 * 16.0 * Lp[a - 1] + n / 8.0;
        printf("valid states %llu of %llu\n", (unsigned long long)nv, (unsigned long long)n);
        printf("(b,x) pairs %.0f, kernel entries %ld\n", pairs, kerneltot);
        printf("u128 additions (both passes) ~ %.3g\n", adds);
        int T = omp_get_max_threads();
        scr = (2.0 * T + 1) * 16.0 * Lp[a - 1] + 16.0 * T * Lp[a - 2] + n / 8.0;
        printf("memory: v float32 %.2f GB + Y %.2f / %.2f / %.2f GB (sum V < 2^64 / 2^80 / 2^127) + scratch %.2f GB (%d threads)\n",
               memV / 1e9, memY / 1e9, 1.25 * memY / 1e9, 2 * memY / 1e9, scr / 1e9, T);
        return 0;
    }

    if (!strcmp(mode, "apply")) {
        if (argc < 7) die("apply a B c in.u64 out.u128");
        V64 = readfile(argv[5], 8);
        for (uint64_t i = 0; i < n; i++) if (!isvalid(i) && V64[i]) die("nonzero input on an invalid state");
        int hi = check_sumV();
        Wfull = malloc(sizeof(u128) * n);
        run_passes(cb_storeW, hi);
        FILE *fo = fopen(argv[6], "wb"); fwrite(Wfull, sizeof(u128), n, fo); fclose(fo);
        return 0;
    }

    if (!strcmp(mode, "power")) {
        if (argc < 7) die("power a B c iters out.f32");
        int iters = atoi(argv[5]);
        uint64_t *V = malloc(8 * n);
        for (uint64_t i = 0; i < n; i++) V[i] = isvalid(i) ? (1ull << 30) : 0;
        Wfull = malloc(sizeof(u128) * n);
        for (int it = 0; it < iters; it++) {
            V64 = V; int hi = check_sumV();
            bestIdx = minIdx = UINT64_MAX; nvalid = 0;
            run_passes(cb_storeW, hi);
            free(Ylo); free(Yhi); free(Yhi16); Yhi = NULL; Yhi16 = NULL;
            u128 mx = 0;
            for (uint64_t i = 0; i < n; i++) if (isvalid(i)) { consider(Wfull[i], V[i], i); if (Wfull[i] > mx) mx = Wfull[i]; }
            long double up = (long double)bestW / bestV, lo = (long double)minW / minV;
            printf("iter %d: lambda in [%.15Lf, %.15Lf]  ^(1/2N): [%.12Lf, %.12Lf]\n", it, lo, up,
                   powl(lo, 1.0L / N2), powl(up, 1.0L / N2));
            fflush(stdout);
            for (uint64_t i = 0; i < n; i++)
                V[i] = isvalid(i) ? (uint64_t)((long double)Wfull[i] / (long double)mx * 1073741824.0L) + 1 : 0;
        }
        float *out = malloc(4 * n);
        uint64_t mx = 0; for (uint64_t i = 0; i < n; i++) if (V[i] > mx) mx = V[i];
        for (uint64_t i = 0; i < n; i++) out[i] = isvalid(i) ? (float)((double)V[i] / mx) : 0.0f;
        FILE *fo = fopen(argv[6], "wb"); fwrite(out, 4, n, fo); fclose(fo);
        return 0;
    }

    if (strcmp(mode, "cert")) die("unknown mode");
    int roundk = -1, doties = 0; const char *Ks_list[32]; int nK = 0;
    for (int i = 6; i < argc; i++) {
        if (!strcmp(argv[i], "--round") && i + 1 < argc) roundk = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ties")) doties = 1;
        else if (!strcmp(argv[i], "--K") && i + 1 < argc) { if (nK < 32) Ks_list[nK++] = argv[++i]; }
        else die("bad option");
    }
    Vbits = readfile(argv[5], 4);
    /* checks: zero exactly on invalid, finite > 0 on valid; choose K */
    uint64_t bad0 = 0, badpos = 0, nval = 0; int K = -100000;
    for (uint64_t i = 0; i < n; i++) {
        uint32_t bits = Vbits[i];
        if (!isvalid(i)) { if ((bits & 0x7fffffff) != 0) { if (!bad0) fprintf(stderr, "nonzero at invalid state %llu\n", (unsigned long long)i); bad0++; } continue; }
        nval++;
        uint32_t E = (bits >> 23) & 255;
        if ((bits >> 31) || E == 255 || (bits & 0x7fffffff) == 0) { if (!badpos) fprintf(stderr, "non-positive/non-finite at valid state %llu\n", (unsigned long long)i); badpos++; continue; }
        uint32_t m = bits & 0x7fffff; int e;
        if (E == 0) e = -149; else { m |= 0x800000; e = (int)E - 150; }
        int need = -e - __builtin_ctz(m);
        if (need > K) K = need;
    }
    printf("valid states %llu; zero-check failures %llu; positivity failures %llu\n",
           (unsigned long long)nval, (unsigned long long)bad0, (unsigned long long)badpos);
    if (bad0 || badpos) die("vector fails sign/support checks");
    if (roundk >= 0) { Kshift = roundk; roundup = 1; printf("ROUND mode: V = ceil(v 2^%d) (bound is for this integer vector)\n", roundk); }
    else {
        Kshift = K;
        /* every V must fit in u64 */
        for (uint64_t i = 0; i < n; i++) if (isvalid(i)) {
            uint32_t bits = Vbits[i], E = (bits >> 23) & 255, m = bits & 0x7fffff; int e;
            if (E == 0) e = -149; else { m |= 0x800000; e = (int)E - 150; }
            int sh = e + K;
            if (sh < 0 && (sh <= -32 || (m & ((1u << -sh) - 1)))) die("internal: K");
            if (32 - __builtin_clz(m) + sh > 63) die("V_s >= 2^63 in exact mode; use --round k");
        }
        printf("EXACT mode: V = v * 2^%d\n", K);
    }
    int hi = check_sumV();
    run_passes(cb_ratio, hi);
    nties = 0; srcY = 1;
    if (doties) { uint64_t st_rev[24]; for (int j = 0; j < a; j++) st_rev[j] = Lp[(a - j) % a];
      ring(st_rev, cb_ties); }   /* re-runs pass 2: doubles its time */
    u128 g = gcd128(bestW, bestV);
    printf("valid states scanned %llu\n", (unsigned long long)nvalid);
    printf("R = max (M M^T V)_s / V_s = "); print_u128(stdout, bestW); printf(" / %llu\n", (unsigned long long)bestV);
    printf("R (reduced) = "); print_u128(stdout, bestW / g); printf(" / "); print_u128(stdout, bestV / g); printf("\n");
    long double R = (long double)bestW / bestV;
    printf("R ~ %.18Lf\nR^(1/2N) ~ %.15Lf   (2N = %d)\n", R, powl(R, 1.0L / N2), N2);
    if (doties) printf("argmax (exact ties: %llu) ", (unsigned long long)nties); else printf("argmax (smallest index among exact ties) "); print_state(stdout, bestIdx);
    printf("min ratio (lower bound on lambda) ~ %.18Lf, ^(1/2N) ~ %.15Lf\n",
           (long double)minW / minV, powl((long double)minW / minV, 1.0L / N2));
    /* certified 10-decimal upper bound */
    {
        long double x = powl(R, 1.0L / N2);
        uint64_t p = (uint64_t)floorl(x * 1e10L) - 3;
        while (!decideK(p, 10, bestW, bestV)) p++;
        int below = decideK(p - 1, 10, bestW, bestV);
        printf("CERTIFIED: K = %llu.%010llu satisfies K^%d >= R (and K-1e-10 does %s)\n",
               (unsigned long long)(p / 10000000000ull), (unsigned long long)(p % 10000000000ull), N2, below ? "TOO (bug?)" : "not");
    }
    for (int i = 0; i < nK; i++) {
        uint64_t p; int d;
        if (!parseK(Ks_list[i], &p, &d)) { printf("K=%s: cannot parse\n", Ks_list[i]); continue; }
        printf("K = %s : K^%d >= R is %s\n", Ks_list[i], N2, decideK(p, d, bestW, bestV) ? "TRUE (kappa_3 <= K certified)" : "FALSE");
    }
    return 0;
}
