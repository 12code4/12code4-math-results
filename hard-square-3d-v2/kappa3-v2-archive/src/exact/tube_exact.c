/* tube_exact.c -- third, independent evaluation of w = M (M^T v) for the diagonal tube
 * (problems/hard-square-3d/notes/diagonal-tube-proof.md), written from the theorem statement only.
 *
 * States: s = (r_0..r_{a-1}), r_i = rank of an independent mask of the cycle C_B (bit z = site z),
 * masks ranked in increasing numeric order; index = sum r_i n^i (r_0 least significant).
 * M(s,t) = 1 iff for all i: s_i & (t_i | t_{i-1}) == 0   (indices mod a).
 *
 * Method: variable elimination around the cycle of 2a lines with the wrap output line fixed
 * (one loop over tau), single thread, no OpenMP.
 *   F_{-1}(x)(y) = sum_x prod_i [x_i ⊥ y_i][x_i ⊥ y_{i-1}]   (= M^T)
 *   F_{+1}(x)(y) = sum_x prod_i [x_i ⊥ y_i][x_i ⊥ y_{i+1}]   (= M)
 *
 * Build:  gcc -O2 -o tube_exact tube_exact.c            (exact, unsigned __int128)
 *         gcc -O2 -DUSE_DOUBLE -o tube_power tube_exact.c -lm   (double, power iteration)
 * Modes:
 *   exact a B vfile.f32 candfile   : exact integers, writes argmax candidates
 *   apply a B infile outfile       : (exact build) text ints in -> M^T v and M M^T v out
 *   power a B iters                : (double build) power iteration with Collatz-Wielandt bracket
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifdef USE_DOUBLE
typedef double T;
#else
typedef unsigned __int128 T;
#endif

static int a, B, n;
static long NS, pw[16];
static int masks[256];
static int *lst[256][256];
static int lcnt[256][256];

static void setup(void) {
    n = 0;
    int full = (1 << B) - 1;
    for (int m = 0; m < (1 << B); m++) {
        int rot = ((m << 1) | (m >> (B - 1))) & full;   /* cyclic neighbour z+1 */
        if (B == 1 ? (m != 0) : ((m & rot) == 0)) masks[n++] = m;
        /* B=2: rot of 01 is 10, so 11 excluded, 01,10 allowed: C_2 = one edge. fine. */
    }
    pw[0] = 1;
    for (int i = 1; i <= a; i++) pw[i] = pw[i - 1] * n;
    NS = pw[a];
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++) {
            lst[p][q] = malloc(sizeof(int) * n);
            lcnt[p][q] = 0;
            for (int x = 0; x < n; x++)
                if (!(masks[x] & masks[p]) && !(masks[x] & masks[q])) lst[p][q][lcnt[p][q]++] = x;
        }
}

/* out = F_delta(in); b1,b2 scratch of NS entries each. */
static void F(const T *in, T *out, int delta, T *b1, T *b2) {
    for (int tau = 0; tau < n; tau++) {
        const T *src = in;
        for (int j = 0; j < a; j++) {
            int k = (delta == -1) ? j : a - 1 - j;
            int last = (j == a - 1);
            T *dst = last ? out : ((j & 1) ? b2 : b1);
            long nlo = pw[k], nhi = pw[a - k - 1], sk = pw[k], sk1 = pw[k + 1];
            for (long hi = 0; hi < nhi; hi++)
                for (long lo = 0; lo < nlo; lo++) {
                    long base = lo + hi * sk1;
                    int e;
                    if (j == 0) e = tau;
                    else if (delta == -1) e = (int)((lo / pw[k - 1]) % n);   /* y_{k-1} */
                    else e = (int)(hi % n);                                   /* y_{k+1} */
                    int d0 = last ? tau : 0, d1 = last ? tau + 1 : n;
                    for (int d = d0; d < d1; d++) {
                        const int *L = lst[e][d];
                        int c = lcnt[e][d];
                        T s = 0;
                        for (int q = 0; q < c; q++) s += src[base + L[q] * sk];
                        dst[base + d * sk] = s;
                    }
                }
            src = dst;
        }
    }
}

#ifndef USE_DOUBLE
static void u128str(T x, char *buf) {
    char tmp[64]; int i = 0;
    if (x == 0) { strcpy(buf, "0"); return; }
    while (x) { tmp[i++] = '0' + (int)(x % 10); x /= 10; }
    for (int j = 0; j < i; j++) buf[j] = tmp[i - 1 - j];
    buf[i] = 0;
}
static T str2u128(const char *s) { T x = 0; while (*s >= '0' && *s <= '9') x = x * 10 + (*s++ - '0'); return x; }
#endif

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: see header\n"); return 1; }
    const char *mode = argv[1];
    a = atoi(argv[2]); B = atoi(argv[3]);
    setup();
    fprintf(stderr, "a=%d B=%d n=%d states=%ld\n", a, B, n, NS);
    T *A0 = malloc(sizeof(T) * NS), *A1 = malloc(sizeof(T) * NS), *A2 = malloc(sizeof(T) * NS), *A3 = malloc(sizeof(T) * NS);
    if (!A0 || !A1 || !A2 || !A3) { fprintf(stderr, "alloc\n"); return 1; }
#ifdef USE_DOUBLE
    if (!strcmp(mode, "power")) {
        int iters = atoi(argv[4]);
        T *A4 = malloc(sizeof(T) * NS);
        for (long i = 0; i < NS; i++) A0[i] = 1.0;
        for (int it = 1; it <= iters; it++) {
            double t0 = now();
            F(A0, A3, -1, A1, A2);                 /* A3 = M^T A0 */
            F(A3, A1, +1, A2, A4);                 /* A1 = M A3 ; scratch A2, A4 */
            double lo = 1e300, hi = 0, mx = 0;
            for (long i = 0; i < NS; i++) {
                double r = A1[i] / A0[i];
                if (r < lo) lo = r; if (r > hi) hi = r;
                if (A1[i] > mx) mx = A1[i];
            }
            for (long i = 0; i < NS; i++) A0[i] = A1[i] / mx;
            printf("it %d  CW bracket lambda in [%.12e, %.12e]  root^(1/2N): [%.10f, %.10f]  (%.1fs)\n", it, lo, hi,
                   pow(lo, 1.0 / (2.0 * a * B)), pow(hi, 1.0 / (2.0 * a * B)), now() - t0);
            fflush(stdout);
        }
        return 0;
    }
#else
    if (!strcmp(mode, "apply")) {
        FILE *f = fopen(argv[4], "r"); char buf[128];
        for (long i = 0; i < NS; i++) { if (fscanf(f, "%127s", buf) != 1) return 2; A0[i] = str2u128(buf); }
        fclose(f);
        T *Y = malloc(sizeof(T) * NS), *W = malloc(sizeof(T) * NS);
        F(A0, Y, -1, A1, A2);
        F(Y, W, +1, A1, A2);
        FILE *g = fopen(argv[5], "w");
        for (long i = 0; i < NS; i++) { char s1[64], s2[64]; u128str(Y[i], s1); u128str(W[i], s2); fprintf(g, "%s %s\n", s1, s2); }
        fclose(g);
        return 0;
    }
    if (!strcmp(mode, "exact")) {
        const char *vf = argv[4], *cf = argv[5];
        FILE *f = fopen(vf, "rb");
        float *vb = malloc(sizeof(float) * NS);
        if (fread(vb, sizeof(float), NS, f) != (size_t)NS) { fprintf(stderr, "short read\n"); return 2; }
        fclose(f);
        /* exact integer scaling: v = m * 2^(e-24), m in [2^23,2^24); V = v * 2^K */
        int emin = 1000, emax = -1000;
        for (long i = 0; i < NS; i++) {
            if (!(vb[i] > 0) || !isfinite(vb[i])) { fprintf(stderr, "nonpositive/nonfinite entry %ld\n", i); return 3; }
            int e; frexpf(vb[i], &e);
            if (e < emin) emin = e; if (e > emax) emax = e;
        }
        int K = 24 - emin;   /* V = f*2^e*2^K with f*2^24 integer, e+K-24 >= 0 */
        uint64_t *V64 = malloc(sizeof(uint64_t) * NS);
        for (long i = 0; i < NS; i++) {
            int e; float fr = frexpf(vb[i], &e);
            uint64_t m = (uint64_t)ldexpf(fr, 24);           /* exact: float32 has 24-bit significand */
            if ((double)m != ldexp((double)fr, 24)) { fprintf(stderr, "mantissa not exact at %ld\n", i); return 4; }
            V64[i] = m << (e + K - 24);
            if (ldexp((double)V64[i], -K) != (double)vb[i]) { fprintf(stderr, "scale check fail %ld\n", i); return 4; }
            A0[i] = V64[i];
        }
        free(vb);
        fprintf(stderr, "exponent range [%d,%d], K=%d, max V < 2^%d\n", emin, emax, K, emax + K);
        /* overflow guard: w_s <= NS*NS*maxV must be < 2^127 */
        if (2 * 64 - 1 < (int)ceil(2 * log2((double)NS)) + emax + K) { fprintf(stderr, "overflow risk\n"); return 5; }
        double t0 = now();
        F(A0, A3, -1, A1, A2);                    /* A3 = y = M^T V */
        fprintf(stderr, "M^T done %.1fs\n", now() - t0);
        T sy = 0; for (long i = 0; i < NS; i++) sy += A3[i];
        F(A3, A0, +1, A1, A2);                    /* A0 = w = M y */
        fprintf(stderr, "M done %.1fs\n", now() - t0);
        T sw = 0; for (long i = 0; i < NS; i++) sw += A0[i];
        long double rmax = 0; long imax = -1;
        for (long i = 0; i < NS; i++) {
            long double r = (long double)A0[i] / (long double)V64[i];
            if (r > rmax) { rmax = r; imax = i; }
        }
        long double thr = rmax * (1.0L - 1e-12L);
        FILE *g = fopen(cf, "w");
        char s1[64], s2[64];
        u128str(sy, s1); u128str(sw, s2);
        fprintf(g, "# a=%d B=%d K=%d sum_y=%s sum_w=%s rmax_ld=%.21Lg imax=%ld\n", a, B, K, s1, s2, rmax, imax);
        long nc = 0;
        for (long i = 0; i < NS; i++) {
            long double r = (long double)A0[i] / (long double)V64[i];
            if (r >= thr) { u128str(A0[i], s2); fprintf(g, "%ld %llu %s\n", i, (unsigned long long)V64[i], s2); nc++; }
        }
        /* also dump a few fixed sample indices for the independent product-formula check */
        long samp[5] = {0, 1, NS / 3, NS / 2 + 12345, NS - 1};
        for (int q = 0; q < 5; q++) { u128str(A0[samp[q]], s2); fprintf(g, "S %ld %llu %s\n", samp[q], (unsigned long long)V64[samp[q]], s2); }
        fclose(g);
        printf("candidates %ld  rmax(long double) = %.21Lg at %ld  sum_y=%s  total %.1fs\n", nc, rmax, imax, s1, now() - t0);
        return 0;
    }
#endif
    fprintf(stderr, "unknown mode\n");
    return 1;
}
