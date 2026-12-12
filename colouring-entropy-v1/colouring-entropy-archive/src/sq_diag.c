/*
 * sq_diag.c -- certified Perron root for proper q-colourings of the square
 * lattice on the diagonal cylinder Z^2 / <(n,-n)>, after summing out one
 * sublattice (see notes/method.md, "Square lattice, diagonal cylinders").
 *
 *   T(x,y) = prod_{k in Z_n} w(x_{k-1}, x_k, y_k, y_{k+1}),  w = q - |{.,.,.,.}|,
 *   x, y in [q]^n (colours of consecutive same-sublattice diagonals).
 *
 * One step adds 2 diagonals = 2n sites.  Bounds:  W <= Lambda_n^{1/(2n)} and
 * W >= (Lambda_{n+1}/Lambda_n)^{1/2}.
 *
 * Symmetry: T commutes with the colour shift c -> c+1 (mod q).  The test
 * vector is stored on y_0 = 0 only (wv, size q^(n-1)) and extended by
 * v(y) = wv(y - y_0), exactly shift invariant.  Ratios are evaluated at x_0 = 0.
 *
 * Matvec, face by face.  Work array A over (X, p_0, ..., p_{n-1}) with X the
 * deferred value of x_{n-1} (needed by face 0) as the least significant digit;
 * the wrap variable y_0 is fixed to 0 and other values of it are recovered by
 * shifting all colours.  Memory q^(n+1) doubles.
 *
 * Certification as in hc3_cyl.c: FE_UPWARD / FE_DOWNWARD re-runs on
 * nonnegative data.  Compile with -frounding-math -ffp-contract=off.
 *
 * Usage: sq_diag q n [max_iter] [tol] [prefix]   (prefix.vec = checkpoint)
 */
#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#pragma STDC FENV_ACCESS ON

static int q, n;
static uint64_t PQ[64];
static double W4[8][8][8][8];
#define BD 8
static uint32_t *shtab[8];

static double now(void) {
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static uint64_t shift_index(uint64_t z, int nd, int c) {
  if (c == 0) return z;
  uint64_t r = 0, mul = 1;
  int d = 0;
  while (d < nd) {
    int take = nd - d < BD ? nd - d : BD;
    uint64_t blk = z % PQ[take]; z /= PQ[take];
    uint64_t s;
    if (take == BD) s = shtab[c][blk];
    else {
      s = 0; uint64_t m = 1, b = blk;
      for (int i = 0; i < take; i++) { int dg = b % q; b /= q; s += m * ((dg + q - c) % q); m *= q; }
    }
    r += mul * s; mul *= PQ[take]; d += take;
  }
  return r;
}

/* wv, u: size q^(n-1), indexed by digits 1..n-1 of y (resp. x); A: q^(n+1) */
static void matvec(const double *wv, double *u, double *A) {
  uint64_t NA = PQ[n + 1], N1 = PQ[n - 1];
  /* face 0: A[X, x0, y1, ...] = w(X, x0, 0, y1) * wv[y1..] ; index X + q*x0 + q^2*(y1..) */
#pragma omp parallel for schedule(static)
  for (uint64_t zp = 0; zp < N1; zp++) {
    int y1 = zp % q;
    double val = wv[zp];
    double *dst = A + zp * q * q;
    for (int x0 = 0; x0 < q; x0++)
      for (int X = 0; X < q; X++) dst[X + q * x0] = W4[X][x0][0][y1] * val;
  }
  /* faces k = 1..n-2: digit k+? layout: digit 0 = X, digit j+1 = position j.
     x_{k-1} at digit k, y_k at digit k+1, y_{k+1} at digit k+2. */
  for (int k = 1; k <= n - 2; k++) {
    uint64_t s = PQ[k];        /* stride of digit k (x_{k-1}) */
    uint64_t blk = PQ[k + 3];
    uint64_t nb = NA / blk;
#pragma omp parallel for schedule(static)
    for (uint64_t b = 0; b < nb; b++) {
      double tmp[8], out[8];
      for (int c = 0; c < q; c++)
        for (int a = 0; a < q; a++) {
          double *base = A + b * blk + (uint64_t)c * PQ[k + 2] + (uint64_t)a * s;
          for (uint64_t lo = 0; lo < s; lo++) {
            for (int y = 0; y < q; y++) tmp[y] = base[lo + (uint64_t)y * PQ[k + 1]];
            for (int x = 0; x < q; x++) {
              double acc = 0.0;
              for (int y = 0; y < q; y++) acc += W4[a][x][y][c] * tmp[y];
              out[x] = acc;
            }
            for (int x = 0; x < q; x++) base[lo + (uint64_t)x * PQ[k + 1]] = out[x];
          }
        }
    }
  }
  /* face n-1: u(x) = sum_c sum_y w(x_{n-2}, x_{n-1}, y, c) * A_c[X=x_{n-1}, x_0..x_{n-2}, y],
     A_c[z] = A[shift_{-c}(z)] over all n+1 digits; x_0 = 0. */
#pragma omp parallel for schedule(static)
  for (uint64_t xp = 0; xp < N1; xp++) {
    /* xp digits: x_1..x_{n-1} */
    int xl = (int)(xp / PQ[n - 2]);
    int xm = n >= 3 ? (int)((xp / PQ[n - 3]) % q) : 0; /* x_{n-2} */
    uint64_t mid = xp % PQ[n - 2];                     /* x_1..x_{n-2} */
    /* A index = X + q*(x_0 + q*(x_1..x_{n-2}) ) + q^n * y */
    uint64_t basez = (uint64_t)xl + q * (0 + q * mid);
    double acc = 0.0;
    for (int c = 0; c < q; c++)
      for (int y = 0; y < q; y++) {
        double f = W4[xm][xl][y][c];
        if (f == 0.0) continue;
        uint64_t z = basez + (uint64_t)y * PQ[n];
        acc += f * A[shift_index(z, n + 1, c)];
      }
    u[xp] = acc;
  }
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: %s q n [max_iter] [tol] [prefix]\n", argv[0]); return 1; }
  q = atoi(argv[1]); n = atoi(argv[2]);
  int max_iter = argc > 3 ? atoi(argv[3]) : 3000;
  double tol = argc > 4 ? atof(argv[4]) : 1e-15;
  const char *prefix = argc > 5 ? argv[5] : NULL;
  if (q < 3 || q > 8 || n < 3 || n > 20) { fprintf(stderr, "bad q or n\n"); return 1; }
  PQ[0] = 1;
  for (int i = 1; i < 64; i++) PQ[i] = PQ[i - 1] * q;
  for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++) for (int d = 0; d < q; d++) {
    int set = (1 << a) | (1 << b) | (1 << c) | (1 << d);
    W4[a][b][c][d] = q - __builtin_popcount(set);
  }
  for (int c = 0; c < q; c++) {
    shtab[c] = malloc(sizeof(uint32_t) * PQ[BD]);
    for (uint64_t z = 0; z < PQ[BD]; z++) {
      uint64_t s = 0, m = 1, b = z;
      for (int i = 0; i < BD; i++) { int dg = b % q; b /= q; s += m * ((dg + q - c) % q); m *= q; }
      shtab[c][z] = (uint32_t)s;
    }
  }
  uint64_t NA = PQ[n + 1], N1 = PQ[n - 1];
  double *wv = malloc(8 * N1), *u = malloc(8 * N1), *A = malloc(8 * NA);
  if (!wv || !u || !A) { fprintf(stderr, "alloc failed (%.1f GB)\n", 8.0 * (NA + 2 * N1) / 1e9); return 1; }
  int loaded = 0;
  char fn[512];
  if (prefix) {
    snprintf(fn, sizeof fn, "%s.vec", prefix);
    FILE *f = fopen(fn, "rb");
    if (f) { loaded = fread(wv, 8, N1, f) == N1; fclose(f); }
    if (loaded) fprintf(stderr, "resumed from %s\n", fn);
  }
  if (!loaded) for (uint64_t i = 0; i < N1; i++) wv[i] = 1.0;
  fesetround(FE_TONEAREST);
  double t0 = now(), tsave = now(), rmin = 0, rmax = 0, best = INFINITY;
  int it, since_best = 0;
  for (it = 1; it <= max_iter; it++) {
    matvec(wv, u, A);
    rmin = INFINITY; rmax = 0; double mx = 0;
    for (uint64_t i = 0; i < N1; i++) {
      double r = u[i] / wv[i];
      if (r < rmin) rmin = r;
      if (r > rmax) rmax = r;
      if (u[i] > mx) mx = u[i];
    }
    for (uint64_t i = 0; i < N1; i++) wv[i] = u[i] / mx;
    double rel = rmax / rmin - 1;
    fprintf(stderr, "q=%d n=%d it=%d rmin=%.17g rmax=%.17g rel=%.3e t=%.1fs\n", q, n, it, rmin, rmax, rel, now() - t0);
    if (rel < tol) break;
    if (rel < best) { best = rel; since_best = 0; } else if (++since_best >= 25) break;
    if (prefix && now() - tsave > 900) {
      FILE *f = fopen(fn, "wb"); if (f) { fwrite(wv, 8, N1, f); fclose(f); }
      tsave = now();
    }
  }
  for (uint64_t i = 0; i < N1; i++) if (!(wv[i] > 0)) { fprintf(stderr, "nonpositive entry\n"); return 2; }
  if (prefix) { FILE *f = fopen(fn, "wb"); if (f) { fwrite(wv, 8, N1, f); fclose(f); } }
  fesetround(FE_UPWARD);
  matvec(wv, u, A);
  double hi = 0;
  for (uint64_t i = 0; i < N1; i++) { volatile double r = u[i] / wv[i]; if (r > hi) hi = r; }
  fesetround(FE_DOWNWARD);
  matvec(wv, u, A);
  double lo = INFINITY;
  for (uint64_t i = 0; i < N1; i++) { volatile double r = u[i] / wv[i]; if (r < lo) lo = r; }
  fesetround(FE_TONEAREST);
  printf("%d %d %d %.20e %.20e %a %a %.1f\n", q, n, it, lo, hi, lo, hi, now() - t0);
  return 0;
}
