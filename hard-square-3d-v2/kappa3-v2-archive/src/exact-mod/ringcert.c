/*
 * ringcert.c -- independent exact check of the Collatz-Wielandt certificate
 *               R = max_s (M M^T V)_s / V_s   for the hard-core model on Z^3.
 *
 * Written from the statement only (not from src/diagtube.c, src/indep/, src/exact/).
 *
 * Setting.  a lines, B even, L = number of independent sets of the cycle C_B
 * (masks with no two cyclically adjacent bits), listed in increasing numeric
 * order; S[r] is the mask of rank r.  An E-state s = (s_0..s_{a-1}), an
 * O-state t = (t_0..t_{a-1}), index = sum_i r_i L^i.
 *   E-line i sits at u = 2i, O-line i at u = 2i+1, so E-line i touches
 *   O-lines i and i-1 (mod a):
 *       M(s,t) = prod_i c(s_i,t_i) c(s_i,t_{i-1}),   c(p,q) = [S[p]&S[q]==0].
 *
 * Exactness.  V_s = v_s * 2^K is an integer (K chosen so that this holds for
 * every float32 v_s, checked).  Everything below is a sum of nonnegative
 * integers held in unsigned __int128; no subtraction, no multiplication.
 * Overflow is impossible: every intermediate value is a partial sum of the
 * terms of some entry of M^T V (<= L^a * maxV) or of M M^T V
 * (<= L^(2a) * maxV); the program checks L^(2a)*maxV < 2^127 before starting.
 *
 * Algorithm for G(y) = sum_x F(x) prod_j c(x_j,y_j) c(x_j,y_{j-1})   (ring):
 *   for every value b of y_{a-1}:
 *     step 0 : x_0 -> y_0   (kernel K_b(y0)   = {x : c(x,y0), c(x,b)})
 *     step k : x_k -> y_k   (kernel K_p(y)    = {x : c(x,y), c(x,p)}, p = y_{k-1}),  k=1..a-2
 *     last   : sum over x_{a-1} in K_{y_{a-2}}(b)
 *   M^T is this map in the original coordinates; M is the same map after the
 *   coordinate reversal j -> -j mod a (then c(t_i,s_i) c(t_i,s_{i+1})).
 *
 * Modes:
 *   ringcert cert  a B vec.f32  cand_out      : W = M M^T V, write candidate maxima
 *   ringcert apply a B vec.u64  W_out.u128    : W = M M^T V for an integer vector (tests)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <time.h>

typedef unsigned __int128 u128;

static int a, B, L;
static int S[1 << 16];
static uint64_t Lp[16];          /* L^j */
static int *kl;                  /* flattened kernel lists */
static int kst[256 * 256 + 1];   /* K_p(y) = kl[kst[p*L+y] .. kst[p*L+y+1]) */
static int Alist[256][256], Acnt[256];

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static int comp(int p, int q) { return (S[p] & S[q]) == 0; }

static void setup(void) {
    L = 0;
    for (int m = 0; m < (1 << B); m++) {
        int rot = ((m << 1) | (m >> (B - 1))) & ((1 << B) - 1);  /* bit z -> bit z+1 mod B */
        if ((m & rot) == 0) S[L++] = m;
    }
    Lp[0] = 1;
    for (int j = 1; j < 16; j++) Lp[j] = Lp[j - 1] * L;
    int tot = 0;
    for (int p = 0; p < L; p++) for (int y = 0; y < L; y++) for (int x = 0; x < L; x++)
        if (comp(x, y) && comp(x, p)) tot++;
    kl = malloc(sizeof(int) * (tot + 1));
    int k = 0;
    for (int p = 0; p < L; p++) for (int y = 0; y < L; y++) {
        kst[p * L + y] = k;
        for (int x = 0; x < L; x++) if (comp(x, y) && comp(x, p)) kl[k++] = x;
    }
    kst[L * L] = k;
    for (int b = 0; b < L; b++) {
        Acnt[b] = 0;
        for (int x = 0; x < L; x++) if (comp(x, b)) Alist[b][Acnt[b]++] = x;
    }
}

/* input source: either an exact u128 array or a float32 vector scaled by 2^K */
static const u128 *Fin128 = NULL;
static const float *Fin32 = NULL;
static const uint64_t *Fin64 = NULL;
static int Kshift = 0;

static inline u128 getF(uint64_t idx) {
    if (Fin128) return Fin128[idx];
    if (Fin64) return (u128)Fin64[idx];
    return (u128)(uint64_t)ldexp((double)Fin32[idx], Kshift);   /* exact: checked in main */
}

/* compute slice G_b (natural layout over routine coords y_0..y_{a-2}) for y_{a-1}=b.
   st[j] = memory stride of routine coordinate j in F.  H: scratch of L^a entries. */
static void ring_slice(int b, const uint64_t *st, u128 *H, u128 *Gb) {
    const uint64_t La1 = Lp[a - 1];
    /* ---- step 0 ---- */
    {
        uint64_t ntask = Lp[a - 2] * (uint64_t)Acnt[b];
        #pragma omp parallel
        {
            u128 f[256];
            #pragma omp for schedule(dynamic, 64)
            for (uint64_t task = 0; task < ntask; task++) {
                uint64_t lowpart = task % Lp[a - 2];        /* x_1..x_{a-2} */
                int xl = Alist[b][task / Lp[a - 2]];        /* x_{a-1} in A(b) */
                uint64_t base = 0, hbase = 0, r = lowpart;
                for (int j = 1; j <= a - 2; j++) { uint64_t d = r % L; r /= L; base += d * st[j]; hbase += d * Lp[j]; }
                base += (uint64_t)xl * st[a - 1];
                hbase += (uint64_t)xl * Lp[a - 1];
                for (int i = 0; i < Acnt[b]; i++) { int x = Alist[b][i]; f[x] = getF(base + (uint64_t)x * st[0]); }
                for (int y = 0; y < L; y++) {
                    u128 s = 0;
                    for (int q = kst[b * L + y]; q < kst[b * L + y + 1]; q++) s += f[kl[q]];
                    H[hbase + y] = s;
                }
            }
        }
    }
    /* ---- steps 1..a-2 (in place on H, natural layout) ---- */
    for (int k = 1; k <= a - 2; k++) {
        uint64_t inner = Lp[k - 1];
        uint64_t nhigh = Lp[a - 2 - k];                     /* x_{k+1}..x_{a-2} */
        uint64_t ntask = nhigh * (uint64_t)Acnt[b] * L;      /* x 's, x_{a-1}, p */
        #pragma omp parallel
        {
            u128 *tmp = malloc(sizeof(u128) * L * inner);
            #pragma omp for schedule(dynamic, 4)
            for (uint64_t task = 0; task < ntask; task++) {
                int p = task % L;
                uint64_t r = task / L;
                uint64_t hi = r % nhigh;
                int xl = Alist[b][r / nhigh];
                uint64_t base = (uint64_t)p * Lp[k - 1] + hi * Lp[k + 1] + (uint64_t)xl * Lp[a - 1];
                for (int i = 0; i < Acnt[p]; i++) {
                    int x = Alist[p][i];
                    memcpy(tmp + (uint64_t)x * inner, H + base + (uint64_t)x * Lp[k], sizeof(u128) * inner);
                }
                for (int y = 0; y < L; y++) {
                    u128 *out = H + base + (uint64_t)y * Lp[k];
                    int q0 = kst[p * L + y], q1 = kst[p * L + y + 1];
                    for (uint64_t i = 0; i < inner; i++) out[i] = 0;
                    for (int q = q0; q < q1; q++) {
                        const u128 *src = tmp + (uint64_t)kl[q] * inner;
                        for (uint64_t i = 0; i < inner; i++) out[i] += src[i];
                    }
                }
            }
            free(tmp);
        }
    }
    /* ---- last step: sum over x_{a-1} ---- */
    #pragma omp parallel for schedule(static)
    for (uint64_t idx = 0; idx < La1; idx++) {
        int p = (int)(idx / Lp[a - 2]);                     /* y_{a-2} */
        u128 s = 0;
        for (int q = kst[p * L + b]; q < kst[p * L + b + 1]; q++) s += H[idx + (uint64_t)kl[q] * La1];
        Gb[idx] = s;
    }
}

static void slice_targets(const uint64_t *st, int b, uint64_t *tgt) {
    /* original memory index for each slice entry */
    #pragma omp parallel for schedule(static)
    for (uint64_t idx = 0; idx < Lp[a - 1]; idx++) {
        uint64_t r = idx, m = (uint64_t)b * st[a - 1];
        for (int j = 0; j <= a - 2; j++) { m += (r % L) * st[j]; r /= L; }
        tgt[idx] = m;
    }
}

static void print_u128(FILE *f, u128 x) {
    char buf[64]; int n = 0;
    if (x == 0) { fputc('0', f); return; }
    while (x) { buf[n++] = '0' + (int)(x % 10); x /= 10; }
    while (n) fputc(buf[--n], f);
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: ringcert cert|apply a B infile outfile\n"); return 1; }
    const char *mode = argv[1];
    a = atoi(argv[2]); B = atoi(argv[3]);
    if (a < 2 || a > 8 || B < 3 || B > 16) { fprintf(stderr, "bad a/B\n"); return 1; }
    setup();
    uint64_t n = Lp[a];
    fprintf(stderr, "a=%d B=%d L=%d states=%llu threads=%d\n", a, B, L, (unsigned long long)n, omp_get_max_threads());
    int cert = strcmp(mode, "cert") == 0;

    FILE *fi = fopen(argv[4], "rb");
    if (!fi) { perror("in"); return 1; }
    void *vin = malloc(n * (cert ? 4 : 8));
    if (fread(vin, cert ? 4 : 8, n, fi) != n) { fprintf(stderr, "short read\n"); return 1; }
    { char c; if (fread(&c, 1, 1, fi) == 1) { fprintf(stderr, "input longer than L^a\n"); return 1; } }
    fclose(fi);

    double maxV = 0;
    if (cert) {
        Fin32 = vin;
        /* choose K: smallest K >= 0 with v*2^K integer for all v; require v > 0 finite normal */
        int K = 0;
        for (uint64_t i = 0; i < n; i++) {
            float x = Fin32[i];
            if (!(x > 0) || !isfinite(x) || !isnormal(x)) { fprintf(stderr, "v[%llu] not positive normal\n", (unsigned long long)i); return 1; }
            uint32_t bits; memcpy(&bits, &x, 4);
            int E = (bits >> 23) & 255; uint32_t mant = (bits & 0x7fffff) | 0x800000;
            int tz = __builtin_ctz(mant);
            int need = 150 - E - tz;                 /* x = mant * 2^(E-150) */
            if (need > K) K = need;
        }
        Kshift = K;
        for (uint64_t i = 0; i < n; i++) {
            double d = ldexp((double)Fin32[i], K);
            if (d >= 9007199254740992.0 || d != floor(d) || (double)(uint64_t)d != d) { fprintf(stderr, "scaling not exact\n"); return 1; }
            if (d > maxV) maxV = d;
        }
        fprintf(stderr, "K=%d maxV=%.6g (2^%.3f)\n", K, maxV, log2(maxV));
    } else {
        Fin64 = vin;
        for (uint64_t i = 0; i < n; i++) if ((double)Fin64[i] > maxV) maxV = (double)Fin64[i];
    }
    /* overflow guard: L^(2a) * maxV < 2^127 */
    double bound = log2((double)L) * 2 * a + log2(maxV + 1);
    fprintf(stderr, "log2 bound on all intermediate values: %.2f\n", bound);
    if (bound >= 127) { fprintf(stderr, "overflow risk\n"); return 1; }

    u128 *H = malloc(sizeof(u128) * n);
    u128 *Y = malloc(sizeof(u128) * n);
    u128 *Gb = malloc(sizeof(u128) * Lp[a - 1]);
    uint64_t *tgt = malloc(sizeof(uint64_t) * Lp[a - 1]);
    if (!H || !Y || !Gb || !tgt) { fprintf(stderr, "oom\n"); return 1; }

    uint64_t st_id[16], st_rev[16];
    for (int j = 0; j < a; j++) { st_id[j] = Lp[j]; st_rev[j] = Lp[(a - j) % a]; }

    double t0 = now();
    /* pass 1: Y = M^T V */
    for (int b = 0; b < L; b++) {
        ring_slice(b, st_id, H, Gb);
        slice_targets(st_id, b, tgt);
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < Lp[a - 1]; i++) Y[tgt[i]] = Gb[i];
    }
    double t1 = now();
    fprintf(stderr, "pass 1 (M^T V) %.1f s\n", t1 - t0);

    /* pass 2: W = M Y */
    Fin128 = Y; Fin32 = NULL; Fin64 = NULL;
    FILE *fo = fopen(argv[5], cert ? "w" : "wb");
    double rmax = 0; uint64_t ncand = 0;
    double *rat = cert ? malloc(sizeof(double) * Lp[a - 1]) : NULL;
    u128 checksum = 0;
    u128 *Wout = cert ? NULL : malloc(sizeof(u128) * n);
    for (int b = 0; b < L; b++) {
        ring_slice(b, st_rev, H, Gb);
        slice_targets(st_rev, b, tgt);
        if (!cert) {
            for (uint64_t i = 0; i < Lp[a - 1]; i++) Wout[tgt[i]] = Gb[i];
            continue;
        }
        double smax = 0;
        const float *v = vin;
        #pragma omp parallel for schedule(static) reduction(max:smax)
        for (uint64_t i = 0; i < Lp[a - 1]; i++) {
            double r = (double)Gb[i] / ldexp((double)v[tgt[i]], Kshift);
            rat[i] = r;
            if (r > smax) smax = r;
        }
        if (smax > rmax) rmax = smax;
        double thr = rmax * (1 - 1e-12);
        for (uint64_t i = 0; i < Lp[a - 1]; i++) {
            checksum += Gb[i];
            if (rat[i] >= thr) {
                fprintf(fo, "%llu ", (unsigned long long)tgt[i]);
                print_u128(fo, Gb[i]);
                fprintf(fo, " %llu %.17g\n", (unsigned long long)ldexp((double)v[tgt[i]], Kshift), rat[i]);
                ncand++;
            }
        }
    }
    if (!cert) fwrite(Wout, sizeof(u128), n, fo);
    fclose(fo);
    double t2 = now();
    fprintf(stderr, "pass 2 (M Y) %.1f s\n", t2 - t1);
    if (cert) {
        fprintf(stderr, "K=%d rmax~%.17g candidates written=%llu\n", Kshift, rmax, (unsigned long long)ncand);
        fprintf(stderr, "sum W mod 2^64 = %llu\n", (unsigned long long)(uint64_t)checksum);
    }
    return 0;
}
