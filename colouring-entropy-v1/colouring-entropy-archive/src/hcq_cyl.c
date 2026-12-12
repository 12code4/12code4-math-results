/* Honeycomb q-colourings, decimated row transfer (method.md, honeycomb section, any q):
 *   T_L(x,y) = prod_{k in Z_n} t(x_k, y_k, y_{k+1}),  t(a,b,c) = q - |{a,b,c}|,  L = 2n.
 * Bounds: (Lambda_{L+2}/Lambda_L)^{1/2} <= W(hc,q) <= Lambda_L^{1/L}.
 * T v by a digit sweep: for each wrap colour c = y_0, digit 0 becomes x_0 (factor t(x_0,c,y_1)),
 * then for k = 1..n-1 digit k (y_k) is summed out into x_k with factor t(x_k, y_k, y_{k+1})
 * (y_n = c). Error: stage 0 one rounding, each later stage q products + q-1 additions of
 * nonnegative numbers, plus q-1 additions over c: fl(Tv) within (1 +- u)^E, E = (n-1)q + q + 1;
 * the ratio adds 1. Output: q n iters %a(min) %a(max) %a(min v) E seconds
 * Usage: hcq_cyl q n [max_iter] [tol]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

static int q, n;
static int64_t N, pw[40];
static double tt[8][8][8];

static void matvec(const double *v, double *u, double *A) {
  memset(u, 0, N * sizeof(double));
  for (int c = 0; c < q; c++) {
    /* stage 0 */
#pragma omp parallel for schedule(static)
    for (int64_t r = 0; r < N / q; r++) {
      int y1 = n > 1 ? (int)(r % q) : c;
      double val = v[c + q * r];
      for (int x0 = 0; x0 < q; x0++) A[x0 + q * r] = tt[x0][c][y1] * val;
    }
    for (int k = 1; k < n; k++) {
      int64_t s = pw[k];
#pragma omp parallel for schedule(static)
      for (int64_t r = 0; r < N / q; r++) {
        int64_t lo = r % s, hi = r / s, base = lo + hi * s * q;
        int yn = (k + 1 < n) ? (int)(hi % q) : c;
        double in[8], out[8];
        for (int y = 0; y < q; y++) in[y] = A[base + y * s];
        for (int x = 0; x < q; x++) {
          double acc = 0.0;
          for (int y = 0; y < q; y++) acc += tt[x][y][yn] * in[y];
          out[x] = acc;
        }
        for (int x = 0; x < q; x++) A[base + x * s] = out[x];
      }
    }
#pragma omp parallel for schedule(static)
    for (int64_t i = 0; i < N; i++) u[i] += A[i];
  }
}

int main(int argc, char **argv) {
  q = atoi(argv[1]); n = atoi(argv[2]);
  int max_iter = argc > 3 ? atoi(argv[3]) : 3000;
  double tol = argc > 4 ? atof(argv[4]) : 1e-14;
  for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++)
    tt[a][b][c] = q - (1 + (b != a) + (c != a && c != b));
  pw[0] = 1; for (int i = 1; i <= n; i++) pw[i] = pw[i - 1] * q;
  N = pw[n];
  double *v = malloc(N * 8), *u = malloc(N * 8), *A = malloc(N * 8);
  if (!v || !u || !A) { fprintf(stderr, "alloc\n"); return 1; }
  for (int64_t i = 0; i < N; i++) v[i] = 1.0;
  double t0 = omp_get_wtime(); int it;
  for (it = 1; it <= max_iter; it++) {
    matvec(v, u, A);
    double mn = 1e300, mx = 0, um = 0;
#pragma omp parallel for reduction(min:mn) reduction(max:mx) reduction(max:um)
    for (int64_t i = 0; i < N; i++) { double r = u[i] / v[i]; if (r < mn) mn = r; if (r > mx) mx = r; if (u[i] > um) um = u[i]; }
#pragma omp parallel for
    for (int64_t i = 0; i < N; i++) v[i] = u[i] / um;
    if (it % 20 == 0) fprintf(stderr, "q=%d n=%d it=%d rel=%.3e t=%.0f\n", q, n, it, mx / mn - 1, omp_get_wtime() - t0);
    if (mx / mn - 1 < tol) break;
  }
  double vmin = 1e300;
  for (int64_t i = 0; i < N; i++) if (v[i] < vmin) vmin = v[i];
  matvec(v, u, A);
  double mn = 1e300, mx = 0;
#pragma omp parallel for reduction(min:mn) reduction(max:mx)
  for (int64_t i = 0; i < N; i++) { double r = u[i] / v[i]; if (r < mn) mn = r; if (r > mx) mx = r; }
  printf("%d %d %d %a %a %a %d %.1f\n", q, n, it, mn, mx, vmin, (n - 1) * q + q + 1, omp_get_wtime() - t0);
  return 0;
}
