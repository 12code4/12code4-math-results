/* Kagome q-colourings: row transfer along the lines, cylinder periodic across P = 2p lines.
 * State a in [q]^P (colours of the line vertices of one column), index sum a_j q^j.
 * T_s = tensor product over blocks (j, j+1), j = s (mod 2), of the q^2 x q^2 matrix
 *   t((a,a'),(b,b')) = [a!=b][a'!=b'] (q - |{a,a',b,b'}|)
 * (the middle vertex of the block summed out). M = T_0 T_1 covers two columns = 6p sites.
 * Power iteration on M, then Collatz-Wielandt: min_i (Mv)_i/v_i <= rho(M) <= max_i (Mv)_i/v_i.
 * Output line: q p iters %a(min ratio) %a(max ratio) %a(min v) seconds
 * Rounding: every block step is a nonnegative sum of at most (q-1)^2 products of exact
 * integers and doubles, so the computed Mv lies within (1 +- u)^E of the exact one
 * componentwise, E = 2p(q-1)^2, and the printed ratio within a further factor (1 +- u).
 * Usage: kag_cyl q p [max_iter] [tol] [vecfile_out]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static int q, p, P;
static long N;
static double tm[64][64];   /* q<=8 */
static long pw[40];

static void apply_block(double *v, int j1, int j2) {
  /* j1 < j2 */
  long s1 = pw[j1], s2 = pw[j2];
  long nlo = s1, nmid = pw[j2 - j1 - 1], nhi = N / pw[j2 + 1];
  long tot = nlo * nmid * nhi;
  int qq = q * q;
#pragma omp parallel for schedule(static)
  for (long r = 0; r < tot; r++) {
    long lo = r % nlo, t = r / nlo, mid = t % nmid, hi = t / nmid;
    long base = lo + mid * s1 * q + hi * s2 * q;
    double in[64], out[64];
    for (int a = 0; a < q; a++)
      for (int b = 0; b < q; b++) in[a * q + b] = v[base + a * s1 + b * s2];
    for (int i = 0; i < qq; i++) {
      double s = 0.0;
      for (int k = 0; k < qq; k++) if (tm[i][k] != 0.0) s += tm[i][k] * in[k];
      out[i] = s;
    }
    for (int a = 0; a < q; a++)
      for (int b = 0; b < q; b++) v[base + a * s1 + b * s2] = out[a * q + b];
  }
}

static void applyT(double *v, int s) {
  for (int j = s; j < P; j += 2) {
    int j2 = (j + 1) % P;
    if (j < j2) apply_block(v, j, j2); else apply_block(v, j2, j);
  }
}
static void applyM(double *v) { applyT(v, 1); applyT(v, 0); }

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
  q = atoi(argv[1]); p = atoi(argv[2]); P = 2 * p;
  int max_iter = argc > 3 ? atoi(argv[3]) : 2000;
  double tol = argc > 4 ? atof(argv[4]) : 1e-13;
  const char *vout = argc > 5 ? argv[5] : NULL;
  pw[0] = 1; for (int i = 1; i <= P; i++) pw[i] = pw[i - 1] * q;
  N = pw[P];
  for (int a = 0; a < q; a++) for (int b = 0; b < q; b++)
    for (int c = 0; c < q; c++) for (int d = 0; d < q; d++) {
      int i = a * q + b, k = c * q + d; /* (a,b) row: axis j1=a, j2=b; (c,d) column */
      double w = 0;
      if (a != c && b != d) {
        int seen[16] = {0}, n = 0;
        int x[4] = {a, b, c, d};
        for (int m = 0; m < 4; m++) if (!seen[x[m]]) { seen[x[m]] = 1; n++; }
        w = q - n;
      }
      tm[i][k] = w;
    }
  double *v = malloc(N * sizeof(double)), *u = malloc(N * sizeof(double));
  if (!v || !u) { fprintf(stderr, "alloc\n"); return 1; }
  for (long i = 0; i < N; i++) v[i] = 1.0;
  double t0 = omp_get_wtime(), lam = 0;
  int it;
  for (it = 1; it <= max_iter; it++) {
    memcpy(u, v, N * sizeof(double));
    applyM(u);
    double mn = 1e300, mx = 0;
#pragma omp parallel for reduction(min:mn) reduction(max:mx)
    for (long i = 0; i < N; i++) { double r = u[i] / v[i]; if (r < mn) mn = r; if (r > mx) mx = r; }
    double vmax = 0;
#pragma omp parallel for reduction(max:vmax)
    for (long i = 0; i < N; i++) if (u[i] > vmax) vmax = u[i];
#pragma omp parallel for
    for (long i = 0; i < N; i++) v[i] = u[i] / vmax;
    lam = vmax;
    if (it % 10 == 0) { fprintf(stderr, "it %d min %.15g max %.15g rel %.3g t %.0f\n", it, mn, mx, mx / mn - 1, omp_get_wtime() - t0); }
    if (mx / mn - 1 < tol) break;
  }
  /* certification pass on the final v */
  double vmin = 1e300;
#pragma omp parallel for reduction(min:vmin)
  for (long i = 0; i < N; i++) if (v[i] < vmin) vmin = v[i];
  memcpy(u, v, N * sizeof(double));
  applyM(u);
  double mn = 1e300, mx = 0;
#pragma omp parallel for reduction(min:mn) reduction(max:mx)
  for (long i = 0; i < N; i++) { double r = u[i] / v[i]; if (r < mn) mn = r; if (r > mx) mx = r; }
  if (vout) { FILE *f = fopen(vout, "wb"); fwrite(v, sizeof(double), N, f); fclose(f); }
  printf("%d %d %d %a %a %a %.1f\n", q, p, it, mn, mx, vmin, omp_get_wtime() - t0);
  fprintf(stderr, "rho in [%.15g, %.15g]  W<=rho^(1/(6p)) = %.12g\n", mn, mx, pow(mx, 1.0 / (6 * p)));
  return 0;
}
