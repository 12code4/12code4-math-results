/* Second, independent certification of Lambda_n = rho(T) for square-lattice q-colourings on the
 * diagonal cylinder Z^2/<(n,-n)> (same transfer matrix as sq_diag.c, written separately):
 *
 *   T(x,y) = prod_{k in Z_n} w(x_{k-1}, x_k, y_k, y_{k+1}),  w(a,b,c,d) = q - |{a,b,c,d}|.
 *
 * Differences from sq_diag.c (on purpose):
 *  - no colour-shift symmetry and no deferred variable: T v is computed for the full vector,
 *    with one pass for each pair (X = x_{n-1}, c = y_0 = y_n), q^n doubles per array;
 *  - ratios over all x (not only x_0 = 0);
 *  - rounding to nearest with an a-priori error bound instead of directed rounding.
 *
 * Error bound.  Every value is a sum of nonnegative terms w * a.  A middle stage costs one
 * rounding per product and q-1 per sum, so a stored value is within a factor (1+-u)^q of the
 * exact value of what it represents, relative to its inputs.  Stage 0 is one product, n-2 middle
 * stages, one final stage, q-1 additions over c: m = 1 + (n-1)q + (q-1) <= nq roundings, and
 * one more for the ratio.  With u = 2^-53:
 *     rho <= max_x fl(ratio) / (1-u)^(nq+1),   rho >= min_x fl(ratio) / (1+u)^(nq+1).
 * No underflow: min v >= 2^-900 is checked; every nonzero intermediate value is >= min v
 * because nonzero w are >= 1.  Final roots in exact rationals: sq_upper2_bound.py.
 *
 * Test vector: either computed here by power iteration (vecfile "-", small n), or read from a
 * sq_diag checkpoint (prefix.vec: q^(n-1) doubles on y_0 = 0, extended by v(y) = wv(y - y_0)).
 * Collatz-Wielandt holds for any positive v, so where v comes from does not matter.
 *
 * Usage: sq_upper2 q n vecfile|- [max_iter] [tol]
 * Output: q n iters hex(min ratio) hex(max ratio) time
 * Compile: gcc -O2 -march=native -fopenmp -ffp-contract=off -o sq_upper2 sq_upper2.c -lm
 */
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int q, n;
static int64_t P[24], N;
static double w[8][8][8][8];

static void matvec(const double *v, double *u, double *A) {
    for (int64_t i = 0; i < N; i++) u[i] = 0.0;
    int64_t Nl = N / q;
    for (int c = 0; c < q; c++)
        for (int X = 0; X < q; X++) {
            /* stage 0: A(x_0, y_1..y_{n-1}) = w(X, x_0, c, y_1) v(c, y_1..y_{n-1}) */
#pragma omp parallel for schedule(static)
            for (int64_t r = 0; r < Nl; r++) {
                int y1 = (int)(r % q);
                double a = v[c + q * r];
                for (int x0 = 0; x0 < q; x0++) A[x0 + q * r] = w[X][x0][c][y1] * a;
            }
            /* stages k = 1..n-2: digit k, y_k -> x_k, factor w(x_{k-1}, x_k, y_k, y_{k+1}) */
            for (int k = 1; k <= n - 2; k++) {
                int64_t s = P[k];
#pragma omp parallel for schedule(static)
                for (int64_t r = 0; r < Nl; r++) {
                    int64_t lo = r % s, hi = r / s;
                    int64_t base = lo + hi * q * s;
                    int xp = (int)((base / P[k - 1]) % q);  /* x_{k-1} */
                    int yn = (int)((base / P[k + 1]) % q);  /* y_{k+1} */
                    double a[8];
                    for (int y = 0; y < q; y++) a[y] = A[base + y * s];
                    for (int x = 0; x < q; x++) {
                        double acc = w[xp][x][0][yn] * a[0];
                        for (int y = 1; y < q; y++) acc = acc + w[xp][x][y][yn] * a[y];
                        A[base + x * s] = acc;
                    }
                }
            }
            /* final stage: u(x_0..x_{n-2}, X) += sum_y w(x_{n-2}, X, y, c) A(x_0..x_{n-2}, y) */
            int64_t sl = P[n - 1];
#pragma omp parallel for schedule(static)
            for (int64_t r = 0; r < sl; r++) {
                int xm = (int)((r / P[n - 2]) % q);       /* x_{n-2} */
                double acc = w[xm][X][0][c] * A[r];
                for (int y = 1; y < q; y++) acc = acc + w[xm][X][y][c] * A[r + y * sl];
                u[r + X * sl] = u[r + X * sl] + acc;
            }
        }
}

static void ratios(const double *v, const double *u, double *rmin, double *rmax) {
    double lo = INFINITY, hi = 0;
    for (int64_t i = 0; i < N; i++) {
        double r = u[i] / v[i];
        if (r < lo) lo = r;
        if (r > hi) hi = r;
    }
    *rmin = lo; *rmax = hi;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: sq_upper2 q n vecfile|- [max_iter] [tol]\n"); return 1; }
    q = atoi(argv[1]); n = atoi(argv[2]);
    const char *vf = argv[3];
    int max_iter = argc > 4 ? atoi(argv[4]) : 3000;
    double tol = argc > 5 ? atof(argv[5]) : 1e-13;
    if (q < 3 || q > 8 || n < 3 || n > 20) { fprintf(stderr, "bad q or n\n"); return 1; }
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++) for (int d = 0; d < q; d++) {
        int seen[8] = {0}, cnt = 0;
        int t[4] = {a, b, c, d};
        for (int i = 0; i < 4; i++) if (!seen[t[i]]) { seen[t[i]] = 1; cnt++; }
        w[a][b][c][d] = q - cnt;
    }
    P[0] = 1; for (int i = 1; i <= n + 1; i++) P[i] = q * P[i - 1];
    N = P[n];
    double *v = malloc(8 * N), *u = malloc(8 * N), *A = malloc(8 * N);
    if (!v || !u || !A) { fprintf(stderr, "out of memory\n"); return 1; }
    double t0 = omp_get_wtime(), rmin, rmax;
    int it = 0;
    if (vf[0] == '-' && vf[1] == 0) {
        for (int64_t i = 0; i < N; i++) v[i] = 1.0;
        for (it = 1; it <= max_iter; it++) {
            matvec(v, u, A);
            ratios(v, u, &rmin, &rmax);
            fprintf(stderr, "q=%d n=%d it=%d rmin=%.17g rmax=%.17g rel=%.3e t=%.1fs\n", q, n, it, rmin, rmax,
                    (rmax - rmin) / rmin, omp_get_wtime() - t0);
            if ((rmax - rmin) / rmin < tol) break;
            double m = 0;
            for (int64_t i = 0; i < N; i++) if (u[i] > m) m = u[i];
            for (int64_t i = 0; i < N; i++) v[i] = u[i] / m;
        }
    } else {
        int64_t N1 = P[n - 1];
        double *wv = malloc(8 * N1);
        FILE *f = fopen(vf, "rb");
        if (!f || (int64_t)fread(wv, 8, N1, f) != N1) { fprintf(stderr, "cannot read %s\n", vf); return 1; }
        fclose(f);
        /* v(y) = wv(y_1 - y_0, ..., y_{n-1} - y_0) */
#pragma omp parallel for schedule(static)
        for (int64_t y = 0; y < N; y++) {
            int y0 = (int)(y % q);
            int64_t z = 0, rest = y / q, m = 1;
            for (int j = 1; j < n; j++) {
                int d = (int)(rest % q); rest /= q;
                z += m * ((d - y0 + q) % q); m *= q;
            }
            v[y] = wv[z];
        }
        free(wv);
    }
    double vmin = INFINITY;
    for (int64_t i = 0; i < N; i++) if (v[i] < vmin) vmin = v[i];
    if (!(vmin >= ldexp(1.0, -900))) { fprintf(stderr, "test vector not positive enough\n"); return 2; }
    matvec(v, u, A);
    ratios(v, u, &rmin, &rmax);
    printf("%d %d %d %a %a %.1f\n", q, n, it, rmin, rmax, omp_get_wtime() - t0);
    return 0;
}
