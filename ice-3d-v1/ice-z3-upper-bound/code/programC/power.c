/* check3/power.c -- certified Collatz-Wielandt upper bound for rho(T_{4,4}).
 *
 * Input : data/N_4x4.bin  (3^16 uint32, N[idx(d)] from enum.c)
 * T(a,b) = N[C - B3(a) + B3(b)],  B3(a) = sum_{s: a_s=1} 3^s,  C = (3^16-1)/2
 *          (digit_s = d_s - 1 = 1 - a_s + b_s).
 * T(a,b) = 0 unless popcount(a) = popcount(b), so T = direct sum of 17 sector blocks.
 * Each block is stored densely as uint16 (all entries <= 2970, checked).
 *
 * Phase 1 (floating point, heuristic only): power iteration on every sector separately,
 *   x <- (T + sigma I) x, normalised per sector, until the Collatz-Wielandt bounds
 *   min_a (Tx)(a)/x(a) <= rho <= max_a (Tx)(a)/x(a) agree to tol.
 * Phase 2 (exact): v(a) = max(1, round(2^61 * x(a)/max_sector x)) as 64-bit ints;
 *   (Tv)(a) computed exactly in __int128; written as text "a v Tv" for all 2^16 a.
 *   The exact max ratio is taken in certify.py with Python Fractions.
 *
 * usage: power N_4x4.bin out.txt [maxiter] [tol] [sigma]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

#define V 16
#define S (1 << V)
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static int nk[V + 1], *st[V + 1];
static uint16_t *M[V + 1];

static void matvec(int k, const double *x, double *y) {
    int n = nk[k];
    const uint16_t *A = M[k];
#pragma omp parallel for schedule(dynamic, 16)
    for (int i = 0; i < n; i++) {
        const uint16_t *r = A + (size_t)i * n;
        double s = 0;
        for (int j = 0; j < n; j++) s += (double)r[j] * x[j];
        y[i] = s;
    }
}

static void print128(FILE *f, unsigned __int128 x) {
    char buf[64]; int p = 63; buf[p] = 0;
    if (x == 0) buf[--p] = '0';
    while (x) { buf[--p] = '0' + (int)(x % 10); x /= 10; }
    fputs(buf + p, f);
}

int main(int argc, char **argv) {
    const char *in = argv[1], *out = argv[2];
    int maxiter = argc > 3 ? atoi(argv[3]) : 3000;
    double tol = argc > 4 ? atof(argv[4]) : 1e-14;
    double sigma = argc > 5 ? atof(argv[5]) : 0.0;
    double t0 = now();
    size_t nb = 1; for (int s = 0; s < V; s++) nb *= 3;
    uint32_t *N = malloc(nb * 4);
    FILE *f = fopen(in, "rb");
    if (!f || fread(N, 4, nb, f) != nb) { fprintf(stderr, "read fail\n"); return 1; }
    fclose(f);
    int64_t B3[S]; int64_t C = (int64_t)(nb - 1) / 2;
    for (int a = 0; a < S; a++) { int64_t b = 0, p = 1; for (int s = 0; s < V; s++) { if (a >> s & 1) b += p; p *= 3; } B3[a] = b; }
    for (int k = 0; k <= V; k++) nk[k] = 0;
    for (int a = 0; a < S; a++) nk[__builtin_popcount(a)]++;
    int pos[S];
    for (int k = 0; k <= V; k++) { st[k] = malloc(nk[k] * sizeof(int)); nk[k] = 0; }
    for (int a = 0; a < S; a++) { int k = __builtin_popcount(a); pos[a] = nk[k]; st[k][nk[k]++] = a; }
    /* off-sector entries must vanish (in-degree sum = 32 forces popcount(a) = popcount(b)) */
    long long offsector_nonzero = 0;
    for (int a = 0; a < S; a += 97) for (int b = 0; b < S; b++)
        if (__builtin_popcount(a) != __builtin_popcount(b) && N[C - B3[a] + B3[b]]) offsector_nonzero++;
    size_t tot = 0; uint32_t mx = 0;
    for (int k = 0; k <= V; k++) {
        int n = nk[k];
        M[k] = malloc((size_t)n * n * sizeof(uint16_t));
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            uint32_t t = N[C - B3[st[k][i]] + B3[st[k][j]]];
            if (t > mx) mx = t;
            M[k][(size_t)i * n + j] = (uint16_t)t;
        }
        tot += (size_t)n * n;
    }
    if (mx > 65535) { fprintf(stderr, "entry too big for uint16\n"); return 1; }
    free(N);
    printf("built %zu sector entries (max T entry %u, off-sector nonzeros in sample: %lld) in %.1fs, threads=%d\n",
           tot, mx, offsector_nonzero, now() - t0, omp_get_max_threads());
    fflush(stdout);

    /* phase 1 */
    double *x = malloc(S * sizeof(double)), *y = malloc(S * sizeof(double));
    double rlo[V + 1], rhi[V + 1];
    for (int a = 0; a < S; a++) x[a] = 1.0;
    double t1 = now(); int it;
    double U = 0, L = 0;
    for (it = 1; it <= maxiter; it++) {
        U = 0; L = 0;
        for (int k = 0; k <= V; k++) {
            int n = nk[k]; double *xk = x + 0, *tmpx = malloc(n * sizeof(double)), *tmpy = malloc(n * sizeof(double));
            (void)xk;
            for (int i = 0; i < n; i++) tmpx[i] = x[st[k][i]];
            matvec(k, tmpx, tmpy);
            double lo = 1e300, hi = 0, nm = 0;
            for (int i = 0; i < n; i++) {
                double r = tmpy[i] / tmpx[i];
                if (r < lo) lo = r; if (r > hi) hi = r;
                tmpy[i] += sigma * tmpx[i];
                if (tmpy[i] > nm) nm = tmpy[i];
            }
            rlo[k] = lo; rhi[k] = hi;
            for (int i = 0; i < n; i++) x[st[k][i]] = tmpy[i] / nm;
            if (hi > U) U = hi; if (lo > L) L = lo;
            free(tmpx); free(tmpy);
        }
        if (it % 25 == 0 || it == 1) { printf("it %d  L=%.15f U=%.15f  rel=%.3e  (%.1fs)\n", it, L, U, (U - L) / L, now() - t1); fflush(stdout); }
        if ((U - L) / L < tol) break;
    }
    printf("phase1 stop it=%d L=%.16f U=%.16f rel=%.3e time %.1fs\n", it, L, U, (U - L) / L, now() - t1);
    for (int k = 0; k <= V; k++) printf("  sector k=%2d n=%5d  CW bounds [%.15f, %.15f]\n", k, nk[k], rlo[k], rhi[k]);
    fflush(stdout);
    (void)y;

    /* phase 2: exact */
    double t2 = now();
    int64_t *vi = malloc(S * sizeof(int64_t));
    double minv = 1;
    for (int k = 0; k <= V; k++) {
        double mxv = 0;
        for (int i = 0; i < nk[k]; i++) if (x[st[k][i]] > mxv) mxv = x[st[k][i]];
        for (int i = 0; i < nk[k]; i++) {
            double q = x[st[k][i]] / mxv; if (q < minv) minv = q;
            long long w = llround(ldexp(q, 61));
            vi[st[k][i]] = w < 1 ? 1 : w;
        }
    }
    printf("min v/max v within sectors: %.3e\n", minv);
    unsigned __int128 *Tv = malloc(S * sizeof(unsigned __int128));
    for (int k = 0; k <= V; k++) {
        int n = nk[k];
#pragma omp parallel for schedule(dynamic, 16)
        for (int i = 0; i < n; i++) {
            const uint16_t *r = M[k] + (size_t)i * n;
            unsigned __int128 s = 0;
            for (int j = 0; j < n; j++) s += (unsigned __int128)r[j] * (uint64_t)vi[st[k][j]];
            Tv[st[k][i]] = s;
        }
    }
    FILE *o = fopen(out, "w");
    for (int a = 0; a < S; a++) { fprintf(o, "%d %lld ", a, (long long)vi[a]); print128(o, Tv[a]); fputc('\n', o); }
    fclose(o);
    printf("phase2 exact Tv written to %s in %.1fs; total %.1fs\n", out, now() - t2, now() - t0);
    return 0;
}
