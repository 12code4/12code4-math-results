/* Second, independent certification of Lambda_L = rho(T_L) for honeycomb 3-colourings.
 *
 * T_L(x,y) = prod_{k in Z_n} t(x_k, y_k, y_{k+1}),  t(a,b,c) = 3 - |{a,b,c}|,  L = 2n.
 *
 * Differences from hc3_cyl.c (on purpose):
 *  - no colour-shift symmetry: T v is computed for the full vector, summing explicitly over
 *    the wrap colour c = y_0 = y_n with a separate pass for each c;
 *  - rounding to nearest throughout, with an a-priori error bound instead of directed rounding.
 *
 * Error bound.  t takes values 0,1,2, so every product t*a is exact.  Each entry of T v is
 * accumulated by 2 additions per stage (n-1 stages) and 2 more over c, all of nonnegative
 * numbers, so fl(Tv)_x lies in [(1-u)^m, (1+u)^m] * (Tv)_x with m = 2n, u = 2^-53.  The ratio
 * costs one more rounding.  Hence
 *     rho <= max_x fl(fl(Tv)_x / v_x) / (1-u)^(2n+1),
 *     rho >= min_x fl(fl(Tv)_x / v_x) / (1+u)^(2n+1).
 * No underflow: we check min v >= 2^-900, and nonzero intermediate values are >= min v.
 * The final scaling by these factors is done exactly in hc3_upper2_bound.py.
 *
 * Usage: hc3_upper2 n [max_iter] [tol]
 * Output: n L iters hex(min ratio) hex(max ratio) time
 * Compile: gcc -O2 -fopenmp -ffp-contract=off -o hc3_upper2 hc3_upper2.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>

static int n;
static int64_t N, pw[40];
static double tt[3][3][3];

static void matvec(const double *v, double *u, double *A) {
    for (int64_t i = 0; i < N; i++) u[i] = 0.0;
    for (int c = 0; c < 3; c++) {
        /* stage 0: digit 0 becomes x_0; A(x_0, y_1..y_{n-1}) = t(x_0, c, y_1) v(c, y_1..) */
        #pragma omp parallel for schedule(static)
        for (int64_t r = 0; r < N / 3; r++) {      /* r encodes y_1..y_{n-1} */
            int64_t vi = c + 3 * r;
            int y1 = (int)(r % 3);
            for (int x0 = 0; x0 < 3; x0++)
                A[x0 + 3 * r] = tt[x0][c][(n > 1) ? y1 : c] * v[vi];
        }
        /* stages k = 1..n-1: digit k: y_k -> x_k with factor t(x_k, y_k, y_{k+1}), y_n = c */
        for (int k = 1; k < n; k++) {
            int64_t s = pw[k];
            #pragma omp parallel for schedule(static)
            for (int64_t r = 0; r < N / 3; r++) {
                int64_t lo = r % s, hi = r / s;
                int64_t base = lo + hi * 3 * s;
                int ynext = (k + 1 < n) ? (int)((base / pw[k + 1]) % 3) : c;
                double a0 = A[base], a1 = A[base + s], a2 = A[base + 2 * s];
                for (int x = 0; x < 3; x++) {
                    double acc = tt[x][0][ynext] * a0;
                    acc = acc + tt[x][1][ynext] * a1;
                    acc = acc + tt[x][2][ynext] * a2;
                    A[base + x * s] = acc;   /* safe: a0,a1,a2 already read */
                }
            }
        }
        #pragma omp parallel for schedule(static)
        for (int64_t i = 0; i < N; i++) u[i] = u[i] + A[i];
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: hc3_upper2 n [max_iter] [tol]\n"); return 1; }
    n = atoi(argv[1]);
    int max_iter = argc > 2 ? atoi(argv[2]) : 2000;
    double tol = argc > 3 ? atof(argv[3]) : 1e-13;
    if (n < 2) { fprintf(stderr, "need n >= 2\n"); return 1; }
    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) for (int c = 0; c < 3; c++) {
        int d = 1 + (b != a) + (c != a && c != b);
        tt[a][b][c] = 3 - d;
    }
    pw[0] = 1; for (int i = 1; i <= n + 1; i++) pw[i] = 3 * pw[i - 1];
    N = pw[n];
    double *v = malloc(N * sizeof(double)), *u = malloc(N * sizeof(double)), *A = malloc(N * sizeof(double));
    if (!v || !u || !A) { fprintf(stderr, "out of memory\n"); return 1; }
    for (int64_t i = 0; i < N; i++) v[i] = 1.0;
    double t0 = omp_get_wtime(), rmin = 0, rmax = 0;
    int it;
    for (it = 1; it <= max_iter; it++) {
        matvec(v, u, A);
        rmin = INFINITY; rmax = 0; double umax = 0;
        for (int64_t i = 0; i < N; i++) {
            double r = u[i] / v[i];
            if (r < rmin) rmin = r;
            if (r > rmax) rmax = r;
            if (u[i] > umax) umax = u[i];
        }
        fprintf(stderr, "n=%d it=%d rmin=%.17g rmax=%.17g rel=%.3e t=%.1fs\n", n, it, rmin, rmax,
                (rmax - rmin) / rmin, omp_get_wtime() - t0);
        if ((rmax - rmin) / rmin < tol) break;
        for (int64_t i = 0; i < N; i++) v[i] = u[i] / umax;
    }
    /* certification pass on the stored v */
    double vmin = INFINITY;
    for (int64_t i = 0; i < N; i++) if (v[i] < vmin) vmin = v[i];
    if (!(vmin >= ldexp(1.0, -900))) { fprintf(stderr, "v too small or not positive\n"); return 2; }
    matvec(v, u, A);
    rmin = INFINITY; rmax = 0;
    for (int64_t i = 0; i < N; i++) {
        double r = u[i] / v[i];
        if (r < rmin) rmin = r;
        if (r > rmax) rmax = r;
    }
    printf("%d %d %d %a %a %.1f\n", n, 2 * n, it, rmin, rmax, omp_get_wtime() - t0);
    return 0;
}
