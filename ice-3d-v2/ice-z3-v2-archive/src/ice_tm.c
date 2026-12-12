/* ice_tm.c -- layer transfer matrix for Eulerian orientations (3-in/3-out) of the
 * cubic-lattice torus Z_m x Z_k x Z_N, transfer along the third axis.
 *
 * State: orientation bits of the m*k vertical edges between two layers
 * (bit = 1: the edge points in the +e3 direction).
 * T(a,b) = number of orientations of the 2mk in-layer edges of the m x k layer
 * torus (Cayley multigraph: a side of length 2 gives double edges) such that every
 * layer vertex has total in-degree 3, given a = vertical edges below the layer and
 * b = vertical edges above.  Vertex s then needs horizontal in-degree 2 - a_s + b_s.
 *
 * T v is computed by a site-by-site sweep (row-major, row length m) with an outer
 * sum over the m in-layer "seam" edges between row k-1 and row 0.  All values are
 * sums of nonnegative terms, so in FE_UPWARD mode the computed T v is >= the exact T v.
 *
 * Usage:
 *   ice_tm m k power ITERS [vecfile]   power iteration (per-popcount-sector normalisation),
 *                                      then certified Collatz-Wielandt pass.
 *   ice_tm m k dump                    print the full matrix T (small sizes).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <fenv.h>
#include <math.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

static int m, k, S;
static uint64_t NST, NF;

static inline int bit(uint64_t x, int p) { return (int)((x >> p) & 1u); }

/* one site step: G = (site s=(i,j)) applied to F */
static void site_step(const double *F, double *G, int s, int i, int upward) {
    const int fb = S + i, xb = S + m, wb = S + m + 1;
    const uint64_t clr = ~((1ull << s) | (1ull << fb) | (1ull << xb) | (1ull << wb));
    #pragma omp parallel
    {
        if (upward) fesetround(FE_UPWARD); else fesetround(FE_TONEAREST);
        #pragma omp for schedule(static)
        for (uint64_t out = 0; out < NF; out++) {
            int a = bit(out, s), U = bit(out, fb), X = bit(out, xb), Wo = bit(out, wb);
            uint64_t base = out & clr;
            double acc = 0.0;
            if (i == 0) {
                /* fresh row: input x=0,w=0. sigma_L = output w (wrap edge), sigma_R = output x */
                int L = Wo, R = X;
                if (m == 1) { acc = 0; }
                for (int b = 0; b < 2; b++) for (int D = 0; D < 2; D++) {
                    if (a != b + R + U - L - D) continue;
                    uint64_t in = base | ((uint64_t)b << s) | ((uint64_t)D << fb);
                    acc += F[in];
                }
            } else if (i < m - 1) {
                int R = X;
                for (int b = 0; b < 2; b++) for (int D = 0; D < 2; D++) for (int L = 0; L < 2; L++) {
                    if (a != b + R + U - L - D) continue;
                    uint64_t in = base | ((uint64_t)b << s) | ((uint64_t)D << fb)
                                       | ((uint64_t)L << xb) | ((uint64_t)Wo << wb);
                    acc += F[in];
                }
            } else { /* last column: sigma_R is the wrap edge (input w); output x=w=0 */
                if (X == 0 && Wo == 0) {
                    for (int b = 0; b < 2; b++) for (int D = 0; D < 2; D++)
                    for (int L = 0; L < 2; L++) for (int R = 0; R < 2; R++) {
                        if (a != b + R + U - L - D) continue;
                        uint64_t in = base | ((uint64_t)b << s) | ((uint64_t)D << fb)
                                           | ((uint64_t)L << xb) | ((uint64_t)R << wb);
                        acc += F[in];
                    }
                }
            }
            G[out] = acc;
        }
    }
}

/* y = T v */
static double *bufA, *bufB;
static void matvec(const double *v, double *y, int upward) {
    memset(y, 0, NST * sizeof(double));
    for (uint64_t c = 0; c < (1ull << m); c++) {
        memset(bufA, 0, NF * sizeof(double));
        for (uint64_t b = 0; b < NST; b++) bufA[b | (c << S)] = v[b];
        double *F = bufA, *G = bufB;
        for (int j = 0; j < k; j++) for (int i = 0; i < m; i++) {
            site_step(F, G, i + m * j, i, upward);
            double *t = F; F = G; G = t;
        }
        if (upward) fesetround(FE_UPWARD); else fesetround(FE_TONEAREST);
        for (uint64_t a = 0; a < NST; a++) y[a] += F[a | (c << S)];
        fesetround(FE_TONEAREST);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    m = atoi(argv[1]); k = atoi(argv[2]); S = m * k;
    if (m < 2 || k < 2) { fprintf(stderr, "need m,k >= 2\n"); return 1; }
    NST = 1ull << S; NF = 1ull << (S + m + 2);
    bufA = malloc(NF * sizeof(double)); bufB = malloc(NF * sizeof(double));
    double *v = malloc(NST * sizeof(double)), *y = malloc(NST * sizeof(double));
    if (!bufA || !bufB || !v || !y) { fprintf(stderr, "oom\n"); return 1; }

    if (!strcmp(argv[3], "dump")) {
        for (uint64_t b = 0; b < NST; b++) {
            memset(v, 0, NST * sizeof(double)); v[b] = 1.0;
            matvec(v, y, 0);
            for (uint64_t a = 0; a < NST; a++) printf("%llu %llu %.0f\n",
                (unsigned long long)a, (unsigned long long)b, y[a]);
        }
        return 0;
    }
    int iters = atoi(argv[4]);
    const char *vecfile = argc > 5 ? argv[5] : NULL;
    int nsec = S + 1;
    double *secnorm = calloc(nsec, sizeof(double));
    int loaded = 0;
    if (vecfile) { FILE *f = fopen(vecfile, "rb");
        if (f) { loaded = fread(v, sizeof(double), NST, f) == NST; fclose(f); } }
    if (!loaded) for (uint64_t b = 0; b < NST; b++) v[b] = 1.0;
    double lam = 0;
    for (int it = 0; it < iters; it++) {
        matvec(v, y, 0);
        /* per-sector normalisation (popcount is conserved by T) */
        memset(secnorm, 0, nsec * sizeof(double));
        for (uint64_t a = 0; a < NST; a++) { int p = __builtin_popcountll(a);
            if (y[a] > secnorm[p]) secnorm[p] = y[a]; }
        /* Rayleigh-type estimate on the middle sector */
        double num = 0, den = 0;
        for (uint64_t a = 0; a < NST; a++) if (__builtin_popcountll(a) == S / 2) { num += y[a] * v[a]; den += v[a] * v[a]; }
        lam = num / den;
        for (uint64_t a = 0; a < NST; a++) v[a] = y[a] / secnorm[__builtin_popcountll(a)];
        if (it % 10 == 0 || it == iters - 1) { fprintf(stderr, "it %d  lambda(mid sector) ~ %.15g\n", it, lam); fflush(stderr); }
    }
    if (vecfile) { FILE *f = fopen(vecfile, "wb"); if (f) { fwrite(v, sizeof(double), NST, f); fclose(f); } }
    for (uint64_t a = 0; a < NST; a++) if (!(v[a] > 0)) { fprintf(stderr, "nonpositive entry %llu\n", (unsigned long long)a); return 2; }
    /* certified pass: y >= T v exactly (upward rounding of nonnegative sums) */
    matvec(v, y, 1);
    fesetround(FE_UPWARD);
    double cw = 0; double secmax[64] = {0};
    for (uint64_t a = 0; a < NST; a++) {
        double r = y[a] / v[a];             /* rounded up */
        int p = __builtin_popcountll(a);
        if (r > secmax[p]) secmax[p] = r;
        if (r > cw) cw = r;
    }
    fesetround(FE_TONEAREST);
    printf("m=%d k=%d lambda_est=%.15g\n", m, k, lam);
    for (int p = 0; p <= S; p++) printf("sector %d CWmax %.17g\n", p, secmax[p]);
    printf("CW_UPPER_HEX %a\nCW_UPPER %.17g\nW_le_approx %.10f\n", cw, cw, pow(cw, 1.0 / S));
    return 0;
}
