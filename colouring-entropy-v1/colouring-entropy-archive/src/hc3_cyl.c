/*
 * hc3_cyl.c -- Perron root of the decimated row transfer matrix for proper
 * 3-colourings of the honeycomb lattice on a cylinder of circumference L = 2n,
 * with a rigorous Collatz-Wielandt enclosure.
 *
 * Model (see notes/method.md).  Brick-wall honeycomb, rows of L sites on a cycle.
 * Summing out the "down" sites of each row leaves the up-site colours
 * x in [3]^n of row j and y in [3]^n of row j+1, with
 *
 *     T(x,y) = prod_{k=0}^{n-1} t(x_k, y_k, y_{k+1 mod n}),
 *     t(a,b,c) = 3 - |{a,b,c}|          (number of colours avoiding a,b,c).
 *
 * T commutes with the global colour shift c -> c+1 (mod 3), so its Perron
 * vector can be taken shift-invariant.  We store v only on y with y_0 = 0
 * (array w of size 3^(n-1)) and define v(y) = w(y - y_0), which makes v exactly
 * shift-invariant by construction.  (Tv)(x) is then shift-invariant too, so the
 * Collatz-Wielandt ratios (Tv)(x)/v(x) only need to be evaluated at x_0 = 0.
 *
 * Matvec: replace y_k by x_k site by site.  The wrap factor
 * t(x_{n-1}, y_{n-1}, y_0) needs y_0 at the end; by shift invariance the slice
 * with y_0 = c equals the y_0 = 0 slice with all digits shifted by -c, so only
 * the y_0 = 0 slice is stored.
 *
 * Certification: every quantity is a sum of products of nonnegative numbers.
 * Re-running the matvec with the FPU rounding mode set to FE_UPWARD gives an
 * elementwise upper bound of the exact Tv for the stored v (FE_DOWNWARD gives
 * a lower bound).  Divisions are done in the same directed mode.  So
 *     rho_lo := min_x down(Tv)(x)/v(x)  <=  Lambda  <=  max_x up(Tv)(x)/v(x) =: rho_hi.
 * Compile with -frounding-math -ffp-contract=off (no -ffast-math).
 *
 * Usage: hc3_cyl n [max_iter] [tol] [outfile_prefix]
 * Output: one line  n L iters rho_lo rho_hi  (printed with %.20e) plus the
 *         same numbers in hexadecimal floating point (%a) for exact re-reading.
 */
#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#pragma STDC FENV_ACCESS ON

static int n;
static uint64_t P3[40];
static double tt[3][3][3]; /* tt[x][y][d] = t(x,y,d) */

static double now(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* shift every base-3 digit of an index with nd digits by -c (mod 3) */
static uint32_t *shtab[3]; /* tables on blocks of B digits */
#define B 9
static uint64_t shift_index(uint64_t z, int nd, int c) {
  if (c == 0) return z;
  uint64_t r = 0, mul = 1;
  int d = 0;
  while (d < nd) {
    int take = nd - d < B ? nd - d : B;
    uint64_t blk = z % P3[take];
    z /= P3[take];
    /* table is for B digits; for a partial block the high digits are 0 and
       shifting them would make them nonzero, so handle partial blocks by loop */
    uint64_t s;
    if (take == B) s = shtab[c][blk];
    else {
      s = 0; uint64_t m = 1, b = blk;
      for (int i = 0; i < take; i++) { int dg = b % 3; b /= 3; s += m * ((dg + 3 - c) % 3); m *= 3; }
    }
    r += mul * s;
    mul *= P3[take];
    d += take;
  }
  return r;
}

/* u[x'] for x' = digits 1..n-1 of x (x_0 = 0); w same layout; A work array 3^n */
static void matvec(const double *w, double *u, double *A) {
  uint64_t N = P3[n], N1 = P3[n - 1];
  /* step 0: A[x0 + 3*z'] = t(x0, 0, y1) * w[z'],  y1 = digit 0 of z' */
#pragma omp parallel for schedule(static)
  for (uint64_t zp = 0; zp < N1; zp++) {
    int y1 = zp % 3;
    double val = w[zp];
    for (int x0 = 0; x0 < 3; x0++) A[3 * zp + x0] = tt[x0][0][y1] * val;
  }
  /* steps k = 1..n-2: replace digit k (y_k) by x_k using d = digit k+1 */
  for (int k = 1; k <= n - 2; k++) {
    uint64_t s = P3[k];       /* stride of digit k */
    uint64_t blk = P3[k + 2]; /* block containing digits 0..k+1 */
    uint64_t nb = N / blk;
#pragma omp parallel for schedule(static)
    for (uint64_t b = 0; b < nb; b++) {
      for (int d = 0; d < 3; d++) {
        double *base = A + b * blk + d * 3 * s;
        for (uint64_t lo = 0; lo < s; lo++) {
          double a0 = base[lo], a1 = base[lo + s], a2 = base[lo + 2 * s];
          /* new[x] = sum_y t(x,y,d) old[y] */
          double r0 = tt[0][0][d] * a0 + tt[0][1][d] * a1 + tt[0][2][d] * a2;
          double r1 = tt[1][0][d] * a0 + tt[1][1][d] * a1 + tt[1][2][d] * a2;
          double r2 = tt[2][0][d] * a0 + tt[2][1][d] * a1 + tt[2][2][d] * a2;
          base[lo] = r0; base[lo + s] = r1; base[lo + 2 * s] = r2;
        }
      }
    }
  }
  /* final step: u(x) = sum_{c} sum_{y} t(x_{n-1}, y, c) * A_c[x_0..x_{n-2}, y],
     A_c[z] = A[shift_{-c}(z)], with x_0 = 0. */
  uint64_t top = P3[n - 1];
#pragma omp parallel for schedule(static)
  for (uint64_t xp = 0; xp < N1; xp++) {
    /* xp encodes x_1..x_{n-1}; x_{n-1} = top digit of xp */
    int xl = (int)(xp / P3[n - 2]);
    uint64_t lowpart = (xp % P3[n - 2]) * 3; /* digits x_0=0, x_1..x_{n-2} */
    double acc = 0.0;
    for (int c = 0; c < 3; c++) {
      for (int y = 0; y < 3; y++) {
        double f = tt[xl][y][c];
        if (f == 0.0) continue;
        uint64_t z = lowpart + (uint64_t)y * top;
        acc += f * A[shift_index(z, n, c)];
      }
    }
    u[xp] = acc;
  }
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s n [max_iter] [tol] [prefix]\n", argv[0]); return 1; }
  n = atoi(argv[1]);
  int max_iter = argc > 2 ? atoi(argv[2]) : 2000;
  double tol = argc > 3 ? atof(argv[3]) : 1e-14;
  const char *prefix = argc > 4 ? argv[4] : NULL;
  if (n < 3 || n > 20) { fprintf(stderr, "n out of range\n"); return 1; }
  P3[0] = 1;
  for (int i = 1; i < 40; i++) P3[i] = 3 * P3[i - 1];
  for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int d = 0; d < 3; d++) {
    int distinct = 1 + (y != x) + (d != x && d != y);
    tt[x][y][d] = 3 - distinct;
  }
  for (int c = 0; c < 3; c++) {
    shtab[c] = malloc(sizeof(uint32_t) * P3[B]);
    for (uint64_t z = 0; z < P3[B]; z++) {
      uint64_t s = 0, m = 1, b = z;
      for (int i = 0; i < B; i++) { int dg = b % 3; b /= 3; s += m * ((dg + 3 - c) % 3); m *= 3; }
      shtab[c][z] = (uint32_t)s;
    }
  }
  uint64_t N = P3[n], N1 = P3[n - 1];
  double *w = malloc(sizeof(double) * N1), *u = malloc(sizeof(double) * N1);
  double *A = malloc(sizeof(double) * N);
  if (!w || !u || !A) { fprintf(stderr, "alloc failed\n"); return 1; }
  /* start vector: optionally read from prefix.vec if present */
  int loaded = 0;
  if (prefix) {
    char fn[512]; snprintf(fn, sizeof fn, "%s.vec", prefix);
    FILE *f = fopen(fn, "rb");
    if (f) { loaded = fread(w, sizeof(double), N1, f) == N1; fclose(f); }
  }
  if (!loaded) for (uint64_t i = 0; i < N1; i++) w[i] = 1.0;
  fesetround(FE_TONEAREST);
  double t0 = now(), rmin = 0, rmax = 0;
  int it, since_best = 0;
  double best = INFINITY;
  for (it = 1; it <= max_iter; it++) {
    matvec(w, u, A);
    rmin = INFINITY; rmax = 0; double mx = 0;
    for (uint64_t i = 0; i < N1; i++) {
      double r = u[i] / w[i];
      if (r < rmin) rmin = r;
      if (r > rmax) rmax = r;
      if (u[i] > mx) mx = u[i];
    }
    for (uint64_t i = 0; i < N1; i++) w[i] = u[i] / mx;
    if (it % 10 == 0 || rmax / rmin - 1 < tol)
      fprintf(stderr, "n=%d it=%d rmin=%.17g rmax=%.17g rel=%.3e  t=%.1fs\n", n, it, rmin, rmax, rmax / rmin - 1, now() - t0);
    if (rmax / rmin - 1 < tol) break;
    /* stop when the spread has hit the rounding floor and stopped improving */
    if (rmax / rmin - 1 < best) { best = rmax / rmin - 1; since_best = 0; }
    else if (++since_best >= 25) break;
    if (prefix && it % 50 == 0) {
      char fn[512]; snprintf(fn, sizeof fn, "%s.vec", prefix);
      FILE *f = fopen(fn, "wb"); if (f) { fwrite(w, sizeof(double), N1, f); fclose(f); }
    }
  }
  for (uint64_t i = 0; i < N1; i++) if (!(w[i] > 0)) { fprintf(stderr, "nonpositive entry\n"); return 2; }
  if (prefix) {
    char fn[512]; snprintf(fn, sizeof fn, "%s.vec", prefix);
    FILE *f = fopen(fn, "wb"); if (f) { fwrite(w, sizeof(double), N1, f); fclose(f); }
  }
  /* certification with directed rounding; w is the fixed test vector */
  fesetround(FE_UPWARD);
  matvec(w, u, A);
  double hi = 0;
  for (uint64_t i = 0; i < N1; i++) { volatile double r = u[i] / w[i]; if (r > hi) hi = r; }
  fesetround(FE_DOWNWARD);
  matvec(w, u, A);
  double lo = INFINITY;
  for (uint64_t i = 0; i < N1; i++) { volatile double r = u[i] / w[i]; if (r < lo) lo = r; }
  fesetround(FE_TONEAREST);
  printf("%d %d %d %.20e %.20e %a %a %.1f\n", n, 2 * n, it, lo, hi, lo, hi, now() - t0);
  return 0;
}
