/*
 * helixsym.c -- exact Collatz-Wielandt certificate for the helical diagonal tube
 * (a,B,c), working on a line-rotation-compressed vector.
 *
 * Independent checker (Claude), 2026-12-07.  Written from the statement in
 * notes/helical-tube-proof.md and the compressed file format only; conventions
 * (masks, ranks, line numbering, validity, M) are those of ../exact-helix/helixcert.c.
 * The lead's operator code was not read.
 *
 * Conventions.  P = F_{B+2} masks of B bits with no two adjacent bits (path,
 * no wrap), ranked by increasing mask.  A full tuple d = (d_0..d_{a-1}) of ranks
 * has full index sum d_i P^i.  It is valid iff no i has bit B-1 of S[d_i] and
 * bit 0 of S[d_{(i+c) mod a}].  c(p,q) = [S[p] & S[q] == 0].
 *   M(s,t) = [s,t valid] prod_i c(s_i,t_i) c(s_i,t_{i-1})   (E line i ~ O lines i, i-1).
 * Rotation rho: (rho d)_i = d_{i-1}.  M(rho s, rho t) = M(s,t), validity is
 * rho-invariant, so M M^T commutes with rho.
 *
 * Compressed layout: only tuples with d_0 = max_i d_i =: m are stored, at
 *   OFF[m] + sum_{i=1}^{a-1} d_i (m+1)^{i-1},   OFF[m] = sum_{v<m} (v+1)^{a-1}.
 * A rotation-invariant vector is determined by these entries.  To read the value
 * of an arbitrary full tuple we rotate it so that its FIRST maximal digit comes to
 * position 0 (canon()).  The input check verifies that all stored tuples of one
 * orbit hold the same value (chain: each stored tuple against the next rotation
 * that also has the maximum in front).
 *
 * Algorithm.  Y = M^T V and W = M Y are computed only at stored tuples.
 * Both passes are the contraction
 *     G(y) = sum_x F(x) prod_{j} c(x_j, y_j) c(x_j, y_{j-1})       (j mod a)
 * with (pass 1) x = s, y = t, F = V, and (pass 2) x_j = t_{-j}, y_j = s_{-j},
 * F = Y (then c(x_j,y_j)c(x_j,y_{j-1}) = c(t_k,s_k)c(t_k,s_{k+1}) with k = -j).
 * In both passes y_0 is the stored tuple's first digit, so the output is wanted
 * exactly on y_0 = m >= y_1..y_{a-1}.  For each m the block G(m, y_1..y_{a-1}),
 * y_j <= m, is accumulated over "units" (x_0, x_{a-1}) = (u, z) with u in A(m):
 *   step 1:  T_1(y_1; x_2..x_{a-2})   = sum_{x_1 in K(m, y_1)} F(u, x_1, .., x_{a-2}, z)
 *   step k:  T_k(y_1..y_k; x_{k+1}..) = sum_{x_k in K(y_{k-1}, y_k)} T_{k-1}(..)   (k = 2..a-2)
 *   final:   G(m, y_1..y_{a-1}) += [c(z,y_{a-2}) c(z,y_{a-1}) c(u,y_{a-1})] T_{a-2}(y_1..y_{a-2})
 * where K(p,q) = {x : c(x,p) c(x,q)} and A(m) = {x : c(x,m)} (the factor c(u,m)).
 * All y-digits run over [0,m], all x-digits over [0,P).  Peak memory: the block
 * (m+1)^{a-1} <= P^{a-1} accumulators and two P^{a-2} tensors; nothing of size P^a.
 * Pass 1 stores Y at stored tuples (0 on invalid ones); pass 2 reads Y through
 * canon(), and needs only the ratio W/V on each block, so W is never stored
 * (except in `apply`, for tests).
 *
 * Exact arithmetic (no floating point in any certified quantity).  V is a u64
 * integer vector: exact mode V = v 2^K (K least such that all are integers,
 * the same rule as helixcert), or --round k: V = ceil(v 2^k).  Accumulators are
 * unsigned __int128.  Every partial sum in pass 1 (tensor entries, block entries)
 * is a sum of V over distinct full tuples, so it is <= sum_full V <= a * sum_stored V
 * (each full tuple rotates to a stored one, at most a full tuples per stored one);
 * pass 2 likewise <= a * sum_stored Y.  Both bounds are computed with overflow
 * checks and required < 2^127.  Y is stored in 8, 10 or 16 bytes per stored tuple
 * as the pass-1 bound is < 2^64, < 2^80 or neither (checked on every store).
 * R = max W/V is found by exact 192-bit cross multiplication; K^{2N} >= R is
 * decided with a small bignum.
 *
 * Modes
 *   helixsym cert  a B c vec.f32 [--round k] [--K dec]... [--force]
 *   helixsym apply a B c vec.u64 out.u128    W = M M^T V on stored tuples (0 on invalid)
 *   helixsym check a B c vec.f32             input checks only (support, sign, orbit invariance, K)
 *   helixsym estimate a B c                  sizes, memory, work
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <time.h>
#include <sys/resource.h>

typedef unsigned __int128 u128;
#define MAXP 160
#define MAXA 20

static int a, B, cc, P, N2, top;
static int S[MAXP];
static unsigned char cm[MAXP][MAXP];          /* c(p,q) */
static int Al[MAXP * MAXP], As[MAXP + 1];       /* A(b) list */
static int *Kl, Ks[MAXP * MAXP + 1];           /* K(p,q) = Kl[Ks[p*P+q] .. Ks[p*P+q+1]) */
static uint64_t Pp[MAXA + 1];                   /* P^k */
static uint64_t OFF[MAXP + 1];                  /* OFF[P] = number of stored tuples */
static uint64_t nst;
static int perm[MAXA];                          /* routine coordinate j -> line perm[j] */

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void die(const char *m) { fprintf(stderr, "ERROR: %s\n", m); exit(2); }
static uint64_t ipow(uint64_t b, int e) { uint64_t r = 1; while (e--) { if (r > UINT64_MAX / (b ? b : 1)) die("ipow overflow"); r *= b; } return r; }

static void setup(void) {
    P = 0;
    for (int m = 0; m < (1 << B); m++) if ((m & (m >> 1)) == 0) { if (P >= MAXP) die("P too large"); S[P++] = m; }
    top = 1 << (B - 1);
    for (int p = 0; p < P; p++) for (int q = 0; q < P; q++) cm[p][q] = (S[p] & S[q]) == 0;
    int k = 0;
    for (int b = 0; b < P; b++) { As[b] = k; for (int x = 0; x < P; x++) if (cm[x][b]) Al[k++] = x; }
    As[P] = k;
    long tot = 0;
    for (int p = 0; p < P; p++) for (int q = 0; q < P; q++) for (int x = 0; x < P; x++) tot += cm[x][p] && cm[x][q];
    Kl = malloc(sizeof(int) * (tot + 1));
    long t = 0;
    for (int p = 0; p < P; p++) for (int q = 0; q < P; q++) {
        Ks[p * P + q] = (int)t;
        for (int x = 0; x < P; x++) if (cm[x][p] && cm[x][q]) Kl[t++] = x;
    }
    Ks[P * P] = (int)t;
    for (int j = 0; j <= a; j++) Pp[j] = ipow(P, j);
    OFF[0] = 0;
    for (int m = 0; m < P; m++) OFF[m + 1] = OFF[m] + ipow(m + 1, a - 1);
    nst = OFF[P];
}

static inline int valid(const int *d) {
    for (int i = 0; i < a; i++) {
        int j = i + cc; if (j >= a) j -= a;
        if ((S[d[i]] & top) && (S[d[j]] & 1)) return 0;
    }
    return 1;
}
/* stored index of the rotation of d that puts its first maximal digit at position 0 */
static inline uint64_t canon(const int *d) {
    int m = d[0], r = 0;
    for (int i = 1; i < a; i++) if (d[i] > m) { m = d[i]; r = i; }
    uint64_t idx = 0, R1 = (uint64_t)m + 1;
    for (int i = a - 1; i >= 1; i--) { int j = i + r; if (j >= a) j -= a; idx = idx * R1 + d[j]; }
    return OFF[m] + idx;
}
/* decode a stored index into its tuple (d_0 = m) */
static void decode(uint64_t idx, int *d) {
    int m = 0; while (OFF[m + 1] <= idx) m++;
    uint64_t q = idx - OFF[m], R1 = m + 1;
    d[0] = m;
    for (int i = 1; i < a; i++) { d[i] = (int)(q % R1); q /= R1; }
}

/* ---------------- vectors ---------------- */
static const uint32_t *Vbits = NULL;      /* compressed float32 input (cert) */
static const uint64_t *V64 = NULL;        /* compressed u64 input (apply) */
static int Kshift = 0, roundup = 0;
static uint64_t *Ylo = NULL, *Yhi = NULL; static uint16_t *Yhi16 = NULL;
static int yclass = 0;                    /* 0: 8 B, 1: 10 B, 2: 16 B */

static inline uint64_t conv(uint32_t bits) {
    if ((bits & 0x7fffffff) == 0) return 0;
    uint32_t E = (bits >> 23) & 255, m = bits & 0x7fffff; int e;
    if (E == 0) e = -149; else { m |= 0x800000; e = (int)E - 150; }
    int sh = e + Kshift;
    if (sh >= 0) return (uint64_t)m << sh;
    if (!roundup) return m >> -sh;          /* exact: low bits zero (checked) */
    if (-sh >= 32) return 1;
    return ((uint64_t)m + ((1ull << -sh) - 1)) >> -sh;
}
static inline uint64_t getV(uint64_t i) { return V64 ? V64[i] : conv(Vbits[i]); }
static inline u128 getY(uint64_t i) {
    if (yclass == 2) return ((u128)Yhi[i] << 64) | Ylo[i];
    if (yclass == 1) return ((u128)Yhi16[i] << 64) | Ylo[i];
    return Ylo[i];
}
static void putY(uint64_t i, u128 g) {
    Ylo[i] = (uint64_t)g;
    if (yclass == 2) Yhi[i] = (uint64_t)(g >> 64);
    else if (yclass == 1) { if (g >> 80) die("Y >= 2^80 in 10-byte storage"); Yhi16[i] = (uint16_t)(g >> 64); }
    else if (g >> 64) die("Y >= 2^64 in 8-byte storage");
}
static int pass_no = 1;            /* 1: read V (F = V), 2: read Y */

/* ---------------- contraction ---------------- */
static u128 *Gblk, *TA, *TB;

static double tprof[3];   /* time in step 1, steps 2..a-2, final add */
static void unit(int m, int u, int z) {
    const uint64_t R1 = m + 1;
    double tp0 = now();
    /* step 1 */
    uint64_t nhi = Pp[a - 3];
    #pragma omp parallel for schedule(static)
    for (uint64_t hi = 0; hi < nhi; hi++) {
        int d[MAXA]; u128 f[MAXP];
        d[perm[0]] = u; d[perm[a - 1]] = z;
        uint64_t q = hi;
        for (int j = 2; j <= a - 2; j++) { d[perm[j]] = (int)(q % P); q /= P; }
        /* canon() with digit x at line q1 = perm[1]: when x is below the maximum mo of the
           other digits, the rotation is fixed (first argmax r0 of the others) and the stored
           index is base + x * w; otherwise call canon() itself */
        int q1 = perm[1], mo = -1, r0 = 0;
        for (int i = 0; i < a; i++) if (i != q1 && d[i] > mo) { mo = d[i]; r0 = i; }
        d[q1] = 0;
        uint64_t base = 0, w = 1, R2 = (uint64_t)mo + 1;
        for (int i = a - 1; i >= 1; i--) { int j = i + r0; if (j >= a) j -= a; base = base * R2 + d[j]; }
        base += OFF[mo];
        { int pos = q1 - r0; if (pos < 0) pos += a; for (int i = 1; i < pos; i++) w *= R2; }
        for (int i = As[m]; i < As[m + 1]; i++) {
            int x = Al[i]; uint64_t idx;
            if (x < mo) idx = base + (uint64_t)x * w; else { d[q1] = x; idx = canon(d); }
            f[x] = pass_no == 1 ? (u128)getV(idx) : getY(idx);
        }
        u128 *out = TA + hi * R1;
        for (uint64_t y = 0; y < R1; y++) {
            u128 s = 0;
            for (int t = Ks[m * P + y]; t < Ks[m * P + y + 1]; t++) s += f[Kl[t]];
            out[y] = s;
        }
    }
    double tp1 = now(); tprof[0] += tp1 - tp0;
    u128 *in = TA, *ob = TB;
    for (int k = 2; k <= a - 2; k++) {
        uint64_t inner = ipow(R1, k - 2), nh = Pp[a - 2 - k], ntask = nh * R1;
        #pragma omp parallel for schedule(dynamic, 1)
        for (uint64_t task = 0; task < ntask; task++) {
            uint64_t p = task % R1, hi = task / R1;
            const u128 *ib = in + inner * (p + R1 * (uint64_t)P * hi);   /* + inner*R1*x */
            for (uint64_t y = 0; y < R1; y++) {
                u128 *o = ob + inner * (p + R1 * (y + R1 * hi));
                int t0 = Ks[p * P + y], t1 = Ks[p * P + y + 1];
                if (inner == 1) {
                    u128 sum = 0;
                    for (int t = t0; t < t1; t++) sum += ib[R1 * Kl[t]];
                    o[0] = sum;
                    continue;
                }
                if (t0 == t1) { memset(o, 0, sizeof(u128) * inner); continue; }
                memcpy(o, ib + inner * R1 * Kl[t0], sizeof(u128) * inner);
                for (int t = t0 + 1; t < t1; t++) {
                    const u128 *src = ib + inner * R1 * Kl[t];
                    for (uint64_t l = 0; l < inner; l++) o[l] += src[l];
                }
            }
        }
        u128 *tmp = in; in = ob; ob = tmp;
    }
    double tp2 = now(); tprof[1] += tp2 - tp1;
    /* final: in = T_{a-2}(y_1..y_{a-2}), size R1^{a-2} */
    uint64_t inner = ipow(R1, a - 3);
    #pragma omp parallel for schedule(dynamic, 1)
    for (uint64_t y = 0; y < R1; y++) {
        if (!(cm[z][y] && cm[u][y])) continue;
        for (uint64_t p = 0; p < R1; p++) {
            if (!cm[z][p]) continue;
            u128 *g = Gblk + inner * (p + R1 * y); const u128 *h = in + inner * p;
            for (uint64_t l = 0; l < inner; l++) g[l] += h[l];
        }
    }
    tprof[2] += now() - tp2;
}

/* operation counts for one unit (estimate mode) */
static void unit_count(int m, int u, int z, double *reads, double *adds) {
    uint64_t R1 = m + 1;
    double sK = 0; for (uint64_t y = 0; y < R1; y++) sK += Ks[m * P + y + 1] - Ks[m * P + y];
    *reads += (double)Pp[a - 3] * (As[m + 1] - As[m]);
    *adds += (double)Pp[a - 3] * sK;
    double sKK = 0; for (uint64_t p = 0; p < R1; p++) for (uint64_t y = 0; y < R1; y++) sKK += Ks[p * P + y + 1] - Ks[p * P + y];
    for (int k = 2; k <= a - 2; k++) *adds += (double)Pp[a - 2 - k] * pow((double)R1, k - 2) * sKK;
    double ny = 0, np = 0;
    for (uint64_t y = 0; y < R1; y++) { ny += cm[z][y] && cm[u][y]; np += cm[z][y]; }
    *adds += ny * np * pow((double)R1, a - 3);
}
static int unit_useful(int m, int u, int z) {
    int ok = 0;
    for (int y = 0; y <= m; y++) if (cm[z][y] && cm[u][y]) ok = 1;
    return ok;
}

/* exact compare W1/V1 ? W2/V2 */
static void mul128x64(u128 w, uint64_t v, uint64_t r[3]) {
    u128 lo = (u128)(uint64_t)w * v, hi = (u128)(uint64_t)(w >> 64) * v;
    u128 mid = (lo >> 64) + (uint64_t)hi;
    r[0] = (uint64_t)lo; r[1] = (uint64_t)mid; r[2] = (uint64_t)((mid >> 64) + (hi >> 64));
}
static int cmpfrac(u128 W1, uint64_t V1, u128 W2, uint64_t V2) {
    uint64_t x[3], y[3];
    mul128x64(W1, V2, x); mul128x64(W2, V1, y);
    for (int i = 2; i >= 0; i--) if (x[i] != y[i]) return x[i] > y[i] ? 1 : -1;
    return 0;
}

/* block -> stored index: y digits y_1..y_{a-1} (base m+1, block index), actual tuple
   e[perm[j]] = y_j, e_0 = m; returns the stored index of e (e_0 = m is maximal) */
static inline uint64_t blk_to_tuple(int m, uint64_t i, int *e) {
    uint64_t R1 = m + 1, q = i;
    e[0] = m;
    for (int j = 1; j < a; j++) { e[perm[j]] = (int)(q % R1); q /= R1; }
    uint64_t idx = 0;
    for (int j = a - 1; j >= 1; j--) idx = idx * R1 + e[j];
    return OFF[m] + idx;
}

/* results of pass 2 */
static u128 bestW = 0, minW = 0; static uint64_t bestV = 1, minV = 1, bestI = UINT64_MAX, minI = UINT64_MAX, nties = 0, nvalid = 0;
static u128 *Wout = NULL;   /* apply mode */

static void finish_block(int m) {
    uint64_t nb = ipow(m + 1, a - 1);
    if (pass_no == 1) {
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < nb; i++) {
            int e[MAXA]; uint64_t idx = blk_to_tuple(m, i, e);
            if (idx != OFF[m] + i) die("internal: pass-1 block index");
            putY(idx, valid(e) ? Gblk[i] : 0);
        }
        return;
    }
    if (Wout) {
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < nb; i++) { int e[MAXA]; uint64_t idx = blk_to_tuple(m, i, e); Wout[idx] = valid(e) ? Gblk[i] : 0; }
        return;
    }
    #pragma omp parallel
    {
        u128 BW = 0, MW = 0; uint64_t BV = 1, BI = UINT64_MAX, MV = 1, MI = UINT64_MAX, C = 0, T = 0;
        #pragma omp for schedule(static)
        for (uint64_t i = 0; i < nb; i++) {
            int e[MAXA]; uint64_t idx = blk_to_tuple(m, i, e);
            if (!valid(e)) continue;
            uint64_t V = getV(idx); u128 W = Gblk[i];
            C++;
            int s = BI == UINT64_MAX ? 1 : cmpfrac(W, V, BW, BV);
            if (s > 0) { BW = W; BV = V; BI = idx; T = 1; }
            else if (s == 0) { T++; if (idx < BI) BI = idx; }
            if (MI == UINT64_MAX || cmpfrac(W, V, MW, MV) < 0) { MW = W; MV = V; MI = idx; }
        }
        #pragma omp critical
        {
            nvalid += C;
            if (BI != UINT64_MAX) {
                int s = bestI == UINT64_MAX ? 1 : cmpfrac(BW, BV, bestW, bestV);
                if (s > 0) { bestW = BW; bestV = BV; bestI = BI; nties = T; }
                else if (s == 0) { nties += T; if (BI < bestI) bestI = BI; }
            }
            if (MI != UINT64_MAX && (minI == UINT64_MAX || cmpfrac(MW, MV, minW, minV) < 0)) { minW = MW; minV = MV; minI = MI; }
        }
    }
}

static void run_pass(int pass) {
    pass_no = pass;
    for (int j = 0; j < a; j++) perm[j] = pass == 1 ? j : (a - j) % a;
    double t0 = now();
    for (int m = 0; m < P; m++) {
        uint64_t nb = ipow(m + 1, a - 1);
        memset(Gblk, 0, sizeof(u128) * nb);
        for (int i = As[m]; i < As[m + 1]; i++) for (int z = 0; z < P; z++) {
            int u = Al[i];
            if (unit_useful(m, u, z)) unit(m, u, z);
        }
        finish_block(m);
        if (m >= P - 4 || getenv("HS_VERBOSE")) fprintf(stderr, "  pass %d block m=%d done, %.1f s\n", pass, m, now() - t0);
        if (getenv("HS_MAXM") && m >= atoi(getenv("HS_MAXM"))) {   /* timing runs only: stop early */
            fprintf(stderr, "HS_MAXM: stopped after pass %d block m=%d, %.2f s (step 1 %.1f s, steps %.1f s, final %.1f s)\n",
                    pass, m, now() - t0, tprof[0], tprof[1], tprof[2]);
            exit(3);
        }
    }
    fprintf(stderr, "pass %d: %.2f s (step 1 %.1f s, steps 2..a-2 %.1f s, final %.1f s)\n", pass, now() - t0, tprof[0], tprof[1], tprof[2]);
    tprof[0] = tprof[1] = tprof[2] = 0;
}

/* chain check: every stored tuple equals the next rotation with the maximum in front */
typedef int (*eqfun)(uint64_t, uint64_t);
static int eqV32(uint64_t i, uint64_t j) { uint32_t x = Vbits[i], y = Vbits[j]; if (!(x & 0x7fffffff) && !(y & 0x7fffffff)) return 1; return x == y; }
static int eqV64(uint64_t i, uint64_t j) { return V64[i] == V64[j]; }
static int eqY(uint64_t i, uint64_t j) { return getY(i) == getY(j); }
static uint64_t orbit_check(eqfun eq, const char *what) {
    uint64_t bad = 0, multi = 0;
    #pragma omp parallel for schedule(static) reduction(+:bad,multi)
    for (uint64_t idx = 0; idx < nst; idx++) {
        int d[MAXA]; decode(idx, d);
        int r = 1; while (r < a && d[r] != d[0]) r++;
        if (r == a) continue;
        multi++;
        int e[MAXA]; for (int i = 0; i < a; i++) e[i] = d[(i + r) % a];
        uint64_t j = 0, R1 = d[0] + 1;
        for (int i = a - 1; i >= 1; i--) j = j * R1 + e[i];
        j += OFF[d[0]];
        if (!eq(idx, j)) bad++;
    }
    fprintf(stderr, "orbit check (%s): %llu stored tuples with a repeated maximum, %llu mismatches\n", what,
            (unsigned long long)multi, (unsigned long long)bad);
    return bad;
}

/* ---------------- bignum for K^{2N} >= R ---------------- */
typedef struct { int n; uint32_t d[1600]; } big;
static void bset(big *x, u128 v) { x->n = 0; while (v) { x->d[x->n++] = (uint32_t)v; v >>= 32; } }
static void bmul(big *x, uint64_t mlt) {
    u128 carry = 0;
    for (int i = 0; i < x->n; i++) { u128 t = (u128)x->d[i] * mlt + carry; x->d[i] = (uint32_t)t; carry = t >> 32; }
    while (carry) { if (x->n >= 1600) die("bignum overflow"); x->d[x->n++] = (uint32_t)carry; carry >>= 32; }
}
static int bcmp_(const big *x, const big *y) {
    if (x->n != y->n) return x->n > y->n ? 1 : -1;
    for (int i = x->n - 1; i >= 0; i--) if (x->d[i] != y->d[i]) return x->d[i] > y->d[i] ? 1 : -1;
    return 0;
}
static int decideK(uint64_t p, int dd, u128 W, uint64_t V) {   /* (p/10^dd)^{2N} >= W/V ? */
    static big L, R; bset(&L, V); bset(&R, W);
    for (int i = 0; i < N2; i++) { bmul(&L, p); for (int j = 0; j < dd; j++) bmul(&R, 10); }
    return bcmp_(&L, &R) >= 0;
}
static int parseK(const char *s, uint64_t *p, int *dd) {
    *p = 0; *dd = 0; int seen = 0;
    for (; *s; s++) {
        if (*s == '.') { if (seen) return 0; seen = 1; continue; }
        if (*s < '0' || *s > '9') return 0;
        if (*p > (UINT64_MAX - 9) / 10) return 0;
        *p = *p * 10 + (*s - '0'); if (seen) (*dd)++;
    }
    return *dd <= 18;
}
static void pu128(FILE *f, u128 x) {
    char b[64]; int k = 0; if (!x) { fputc('0', f); return; }
    while (x) { b[k++] = '0' + (int)(x % 10); x /= 10; }
    while (k) fputc(b[--k], f);
}
static u128 gcd128(u128 x, u128 y) { while (y) { u128 t = x % y; x = y; y = t; } return x; }
static void ptuple(FILE *f, uint64_t idx) {
    int d[MAXA]; decode(idx, d);
    fprintf(f, "stored %llu = full index ", (unsigned long long)idx);
    uint64_t fi = 0; for (int i = a - 1; i >= 0; i--) fi = fi * P + d[i];
    fprintf(f, "%llu, lines", (unsigned long long)fi);
    for (int i = 0; i < a; i++) { fputc(' ', f); for (int zz = 0; zz < B; zz++) fputc((S[d[i]] >> zz) & 1 ? '1' : '0', f); }
    fprintf(f, " (bit z left to right, line 0 first)\n");
}

static void *readfile(const char *fn, size_t el) {
    FILE *f = fopen(fn, "rb"); if (!f) { perror(fn); exit(2); }
    void *b = malloc(nst * el); if (!b) die("oom input");
    if (fread(b, el, nst, f) != nst) die("input shorter than the number of stored tuples");
    char ch; if (fread(&ch, 1, 1, f) == 1) die("input longer than the number of stored tuples");
    fclose(f); return b;
}

static void alloc_work(void) {
    Gblk = malloc(sizeof(u128) * Pp[a - 1]);
    TA = malloc(sizeof(u128) * Pp[a - 2]); TB = malloc(sizeof(u128) * Pp[a - 2]);
    if (!Gblk || !TA || !TB) die("oom work buffers");
}
/* sum over stored entries of a function, with overflow check; returns a * sum */
static u128 bound_sum(int which) {
    u128 s = 0; int of = 0;
    for (uint64_t i = 0; i < nst; i++) {
        u128 v = which == 1 ? (u128)getV(i) : getY(i);
        if (__builtin_add_overflow(s, v, &s)) of = 1;
    }
    u128 r;
    if (of || __builtin_mul_overflow(s, (u128)a, &r) || (r >> 127)) die("a * sum >= 2^127: accumulators could overflow");
    fprintf(stderr, "pass %d bound: a * sum_stored = 2^%.2f\n", which, log2((double)r));
    return r;
}
static void alloc_Y(u128 bound1) {
    yclass = (bound1 >> 80) ? 2 : (bound1 >> 64) ? 1 : 0;
    Ylo = malloc(8 * nst);
    if (yclass == 2) Yhi = malloc(8 * nst);
    if (yclass == 1) Yhi16 = malloc(2 * nst);
    if (!Ylo || (yclass == 2 && !Yhi) || (yclass == 1 && !Yhi16)) die("oom Y");
    fprintf(stderr, "Y storage: %d bytes per stored tuple\n", yclass == 0 ? 8 : yclass == 1 ? 10 : 16);
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage:\n  helixsym cert a B c vec.f32 [--round k] [--K dec]... [--force]\n"
                        "  helixsym apply a B c vec.u64 out.u128\n  helixsym estimate a B c\n");
        return 1;
    }
    const char *mode = argv[1];
    a = atoi(argv[2]); B = atoi(argv[3]); int craw = atoi(argv[4]);
    if (a < 3 || a > MAXA || B < 2 || B > 10 || (B & 1)) die("need 3 <= a <= 20, B even in [2,10]");
    cc = ((craw % a) + a) % a;
    N2 = 2 * a * B;
    setup();
    fprintf(stderr, "a=%d B=%d c=%d (c mod a = %d) P=%d stored=%llu (full %llu) N=%d threads=%d\n", a, B, craw, cc, P,
            (unsigned long long)nst, (unsigned long long)Pp[a], a * B, omp_get_max_threads());

    if (!strcmp(mode, "estimate")) {
        uint64_t nv = 0;
        for (uint64_t i = 0; i < nst; i++) { int d[MAXA]; decode(i, d); nv += valid(d); }
        double rd = 0, ad = 0, units = 0;
        for (int m = 0; m < P; m++) {
            for (int i = As[m]; i < As[m + 1]; i++) for (int z = 0; z < P; z++)
                if (unit_useful(m, Al[i], z)) { units++; unit_count(m, Al[i], z, &rd, &ad); }
            printf("  through block m=%2d: %.4g reads, %.4g adds (cumulative, one pass)\n", m, rd, ad);
        }
        printf("stored tuples %llu, valid stored %llu\n", (unsigned long long)nst, (unsigned long long)nv);
        printf("units per pass %.0f; per pass: %.3g random reads (canon), %.3g u128 additions\n", units, rd, ad);
        double gb = 1e9;
        printf("memory: v float32 %.2f GB + Y %.2f / %.2f / %.2f GB (8/10/16 B) + block %.2f GB + tensors %.2f GB\n",
               4.0 * nst / gb, 8.0 * nst / gb, 10.0 * nst / gb, 16.0 * nst / gb, 16.0 * Pp[a - 1] / gb, 32.0 * Pp[a - 2] / gb);
        return 0;
    }

    if (!strcmp(mode, "apply")) {
        if (argc < 7) die("apply a B c in.u64 out.u128");
        V64 = readfile(argv[5], 8);
        for (uint64_t i = 0; i < nst; i++) { int d[MAXA]; decode(i, d); if (!valid(d) && V64[i]) die("nonzero input on an invalid stored tuple"); }
        if (orbit_check(eqV64, "input")) die("input is not rotation-invariant");
        u128 b1 = bound_sum(1);
        alloc_Y(b1); alloc_work();
        run_pass(1);
        if (orbit_check(eqY, "Y = M^T V")) die("Y not rotation-invariant (bug)");
        bound_sum(2);
        Wout = malloc(sizeof(u128) * nst); if (!Wout) die("oom W");
        run_pass(2);
        FILE *fo = fopen(argv[6], "wb"); if (fwrite(Wout, sizeof(u128), nst, fo) != nst) die("write"); fclose(fo);
        return 0;
    }

    if (strcmp(mode, "cert") && strcmp(mode, "check")) die("unknown mode");
    int checkonly = !strcmp(mode, "check");
    int roundk = -1, force = 0; const char *Klist[32]; int nK = 0;
    for (int i = 6; i < argc; i++) {
        if (!strcmp(argv[i], "--round") && i + 1 < argc) roundk = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--K") && i + 1 < argc) { if (nK < 32) Klist[nK++] = argv[++i]; }
        else if (!strcmp(argv[i], "--force")) force = 1;
        else die("bad option");
    }
    double tstart = now();
    Vbits = readfile(argv[5], 4);
    uint64_t bad0 = 0, badpos = 0, nval = 0; int K = -100000;
    for (uint64_t i = 0; i < nst; i++) {
        int d[MAXA]; decode(i, d);
        uint32_t bits = Vbits[i];
        if (!valid(d)) { if (bits & 0x7fffffff) { if (!bad0) fprintf(stderr, "nonzero at invalid stored %llu\n", (unsigned long long)i); bad0++; } continue; }
        nval++;
        uint32_t E = (bits >> 23) & 255;
        if ((bits >> 31) || E == 255 || !(bits & 0x7fffffff)) { if (!badpos) fprintf(stderr, "non-positive/non-finite at valid stored %llu\n", (unsigned long long)i); badpos++; continue; }
        uint32_t mm = bits & 0x7fffff; int e;
        if (E == 0) e = -149; else { mm |= 0x800000; e = (int)E - 150; }
        int need = -e - __builtin_ctz(mm);
        if (need > K) K = need;
    }
    printf("valid stored tuples %llu; zero-check failures %llu; positivity failures %llu\n",
           (unsigned long long)nval, (unsigned long long)bad0, (unsigned long long)badpos);
    if (bad0 || badpos) die("vector fails sign/support checks");
    uint64_t orbbad = orbit_check(eqV32, "input");
    printf("orbit check: %llu mismatches\n", (unsigned long long)orbbad);
    if (checkonly) {
        printf("exact-mode scale K = %d\n", K);
        double sv = 0, mx = 0, mn = 1e300;
        for (uint64_t i = 0; i < nst; i++) { float f; memcpy(&f, &Vbits[i], 4); if (f > 0) { sv += f; if (f > mx) mx = f; if (f < mn) mn = f; } }
        printf("valid entries: max %.9g, min %.9g (ratio 2^%.2f), sum over stored %.9g\n", mx, mn, log2(mx / mn), sv);
        return orbbad ? 1 : 0;
    }
    if (orbbad && !force) die("input is not rotation-invariant (use --force to read it through canon() anyway)");
    if (roundk >= 0) { Kshift = roundk; roundup = 1; printf("ROUND mode: V = ceil(v 2^%d) (bound is for this integer vector)\n", roundk); }
    else {
        Kshift = K;
        for (uint64_t i = 0; i < nst; i++) {
            uint32_t bits = Vbits[i]; if (!(bits & 0x7fffffff)) continue;
            uint32_t E = (bits >> 23) & 255, mm = bits & 0x7fffff; int e;
            if (E == 0) e = -149; else { mm |= 0x800000; e = (int)E - 150; }
            int sh = e + K;
            if (sh < 0 && (sh <= -32 || (mm & ((1u << -sh) - 1)))) die("internal: K");
            if (32 - __builtin_clz(mm) + sh > 63) die("V_s >= 2^63 in exact mode; use --round k");
        }
        printf("EXACT mode: V = v * 2^%d\n", K);
    }
    fflush(stdout);
    u128 b1 = bound_sum(1);
    alloc_Y(b1); alloc_work();
    run_pass(1);
    uint64_t ybad = orbit_check(eqY, "Y = M^T V");
    if (ybad && !force) die("Y not rotation-invariant");
    bound_sum(2);
    run_pass(2);
    u128 g = gcd128(bestW, bestV);
    printf("valid stored tuples scanned %llu\n", (unsigned long long)nvalid);
    printf("R = max (M M^T V)_s / V_s = "); pu128(stdout, bestW); printf(" / %llu\n", (unsigned long long)bestV);
    printf("R (reduced) = "); pu128(stdout, bestW / g); printf(" / "); pu128(stdout, bestV / g); printf("\n");
    long double R = (long double)bestW / bestV;
    printf("R ~ %.18Lf\nR^(1/2N) ~ %.15Lf   (2N = %d)\n", R, powl(R, 1.0L / N2), N2);
    printf("argmax (%llu exact ties among stored tuples; smallest stored index shown) ", (unsigned long long)nties); ptuple(stdout, bestI);
    g = gcd128(minW, minV);
    printf("min ratio (reduced) = "); pu128(stdout, minW / g); printf(" / "); pu128(stdout, minV / g); printf("\n");
    printf("min ratio (lower bound on lambda) ~ %.18Lf, ^(1/2N) ~ %.15Lf\n", (long double)minW / minV, powl((long double)minW / minV, 1.0L / N2));
    {
        long double x = powl(R, 1.0L / N2);
        uint64_t p = (uint64_t)floorl(x * 1e10L) - 3;
        while (!decideK(p, 10, bestW, bestV)) p++;
        int below = decideK(p - 1, 10, bestW, bestV);
        printf("CERTIFIED: K = %llu.%010llu satisfies K^%d >= R (and K-1e-10 does %s)\n",
               (unsigned long long)(p / 10000000000ull), (unsigned long long)(p % 10000000000ull), N2, below ? "TOO (bug?)" : "not");
    }
    for (int i = 0; i < nK; i++) {
        uint64_t p; int dd;
        if (!parseK(Klist[i], &p, &dd)) { printf("K=%s: cannot parse\n", Klist[i]); continue; }
        printf("K = %s : K^%d >= R is %s\n", Klist[i], N2, decideK(p, dd, bestW, bestV) ? "TRUE (kappa_3 <= K certified)" : "FALSE");
    }
    struct rusage ru; getrusage(RUSAGE_SELF, &ru);
    printf("total time %.1f s, peak RSS %.2f GB\n", now() - tstart, ru.ru_maxrss / 1048576.0);
    return 0;
}
