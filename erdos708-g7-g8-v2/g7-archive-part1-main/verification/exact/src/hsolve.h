/* hsolve.h -- independent exact solver for Erdos #708 window cover numbers.
 *
 * Given P = prod p_j^{e_j} and window length M, decides whether some window
 * I_x = {x+1..x+M} has h(P, I_x) >= T, where h = min |B|, B subset of I_x,
 * P | prod B.
 *
 * Reductions (proved in REPORT.md):
 *  R1 capped valuations: only min(v_p(t), e_p) matters, so h(I_x) depends only
 *     on (x mod p^{e_p})_p, chosen independently by CRT.
 *  R2 per-prime minimal patterns: h is non-increasing when any capped valuation
 *     increases, so per prime only pointwise-minimal valuation patterns on
 *     positions 1..M are needed (see gen_patterns).
 *  R3 branch and bound over primes: with primes S assigned, any completion has
 *     h <= h_S + sum_{p not in S} cmax_p; prune when that is <= T-1.
 *  Exact cover at a node: positions touched by >= 2 assigned primes ("multi")
 *     are enumerated by include/exclude DFS; positions touched by one prime
 *     ("single") are filled greedily per prime (largest values first), which is
 *     optimal since singles of distinct primes are disjoint.
 */
#ifndef HSOLVE_H
#define HSOLVE_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXP 24
#define INF 1000000

typedef struct {
  int np, M;
  int p[MAXP], e[MAXP];
  int L[MAXP];
  int npat[MAXP];
  int *off[MAXP];           /* off[j][k]..off[j][k+1]: entries of pattern k */
  int *pos[MAXP];
  unsigned char *val[MAXP];
  int cmax[MAXP];
  /* search state */
  int order[MAXP];
  int rem[MAXP + 1];
  unsigned char *cur;       /* (M+1) * np */
  int choice[MAXP];         /* pattern index chosen per prime (by prime idx) */
  long long nodes, leaves;
  int found, aborted;
  int best_choice[MAXP];
} Inst;

static int ipow(int p, int k) { long long r = 1; while (k--) r *= p; return (int)r; }

/* greedy single-prime fill: min #positions from multiset of values to reach r */
static int fill_greedy(int *hist, int maxv, int r) {
  int cnt = 0;
  for (int v = maxv; v >= 1 && r > 0; v--) {
    int h = hist[v];
    while (h > 0 && r > 0) { r -= v; h--; cnt++; }
  }
  return r > 0 ? INF : cnt;
}

static void gen_patterns(Inst *I, int j) {
  int p = I->p[j], e = I->e[j], M = I->M;
  int L = 0; long long q = 1;
  while (q * p <= M) { q *= p; L++; }
  I->L[j] = L;
  int k = e < L ? e : L;
  int pk = ipow(p, k);
  int perpat = M / p + 2;
  int maxpat = pk * (e > L ? p : 1);
  I->off[j] = malloc(sizeof(int) * (maxpat + 1));
  I->pos[j] = malloc(sizeof(int) * (size_t)maxpat * perpat);
  I->val[j] = malloc((size_t)maxpat * perpat);
  int np = 0, ne = 0;
  int *tp = malloc(sizeof(int) * perpat); unsigned char *tv = malloc(perpat);
  int cm = 0;
  for (int r = 0; r < pk; r++) {
    int n = 0;
    int i0 = (p - r % p) % p; if (i0 == 0) i0 = p;
    for (int i = i0; i <= M; i += p) {
      int t = r + i, v = 0;
      while (v < k && t % p == 0) { t /= p; v++; }
      tp[n] = i; tv[n] = (unsigned char)v; n++;
    }
    int c = 0;
    if (e > L) for (int a = 0; a < n; a++) if (tv[a] == L) c++;
    int variants = (e > L && c == p) ? p : 1;
    int idxL = -1;
    for (int w = 0; w < variants; w++) {
      I->off[j][np] = ne;
      int seen = 0;
      for (int a = 0; a < n; a++) {
        unsigned char v = tv[a];
        if (variants > 1 && v == L) { if (seen == w) v = (unsigned char)(L + 1); seen++; }
        I->pos[j][ne] = tp[a]; I->val[j][ne] = v; ne++;
      }
      (void)idxL;
      /* cmax: greedy fill of this pattern */
      int hist[64] = {0}, mv = 0;
      for (int a = I->off[j][np]; a < ne; a++) { int v = I->val[j][a]; hist[v]++; if (v > mv) mv = v; }
      int f = fill_greedy(hist, mv, e);
      if (f > cm) cm = f;
      np++;
    }
  }
  I->off[j][np] = ne;
  I->npat[j] = np;
  I->cmax[j] = cm;
  free(tp); free(tv);
}

/* ---- exact cover decision for assigned primes (first d in order) ---- */
typedef struct {
  int d;               /* number of assigned primes */
  int prim[MAXP];      /* prime indices */
  int nm;              /* multi positions */
  unsigned char *mv;   /* nm * d values */
  int hist[MAXP][64];
  int maxv[MAXP];      /* max value over all available positions per prime */
  int K;
} CovCtx;

static int cover_dfs(CovCtx *C, int idx, int cnt, int *rem) {
  int d = C->d;
  /* singles-only completion */
  int fill = 0;
  for (int a = 0; a < d && fill < INF; a++) if (rem[a] > 0) {
    int f = fill_greedy(C->hist[a], C->maxv[a], rem[a]);
    fill = f >= INF ? INF : fill + f;
  }
  if (fill < INF && cnt + fill <= C->K) return 1;
  if (idx >= C->nm || cnt >= C->K) return 0;
  int lb = 0;
  for (int a = 0; a < d; a++) if (rem[a] > 0) {
    if (C->maxv[a] == 0) return 0;
    int l = (rem[a] + C->maxv[a] - 1) / C->maxv[a];
    if (l > lb) lb = l;
  }
  if (cnt + lb > C->K) return 0;
  int nr[MAXP]; int useful = 0;
  unsigned char *v = C->mv + (size_t)idx * d;
  for (int a = 0; a < d; a++) { int x = rem[a] - v[a]; if (v[a] && rem[a] > 0) useful = 1; nr[a] = x < 0 ? 0 : x; }
  if (useful && cover_dfs(C, idx + 1, cnt + 1, nr)) return 1;
  return cover_dfs(C, idx + 1, cnt, rem);
}

static unsigned char *g_mvbuf = NULL; static size_t g_mvcap = 0;
static int *g_mark = NULL; static int g_markcap = 0, g_stamp = 0;

/* returns 1 if the demands of the first d primes in order can be covered by <= K positions */
static int coverable(Inst *I, int d, int K) {
  if (K < 0) return 0;
  CovCtx C; C.d = d; C.K = K; C.nm = 0;
  int np = I->np;
  for (int a = 0; a < d; a++) { C.prim[a] = I->order[a]; memset(C.hist[a], 0, sizeof(C.hist[a])); C.maxv[a] = 0; }
  if (g_markcap < I->M + 1) { free(g_mark); g_markcap = I->M + 1; g_mark = calloc(g_markcap, sizeof(int)); g_stamp = 0; }
  g_stamp++;
  /* collect positions */
  size_t need = 0;
  for (int a = 0; a < d; a++) { int j = C.prim[a]; int k = I->choice[j]; need += I->off[j][k + 1] - I->off[j][k]; }
  need *= d;
  if (need > g_mvcap) { free(g_mvbuf); g_mvcap = need * 2 + 64; g_mvbuf = malloc(g_mvcap); }
  C.mv = g_mvbuf;
  /* sort multis by total contribution desc: simple insertion afterwards */
  for (int a = 0; a < d; a++) {
    int j = C.prim[a]; int k = I->choice[j];
    for (int t = I->off[j][k]; t < I->off[j][k + 1]; t++) {
      int i = I->pos[j][t];
      if (g_mark[i] == g_stamp) continue;
      g_mark[i] = g_stamp;
      unsigned char *row = I->cur + (size_t)i * np;
      int nz = 0, last = -1;
      for (int b = 0; b < d; b++) if (row[C.prim[b]]) { nz++; last = b; }
      if (nz == 1) {
        int v = row[C.prim[last]]; C.hist[last][v]++; if (v > C.maxv[last]) C.maxv[last] = v;
      } else {
        unsigned char *dst = C.mv + (size_t)C.nm * d;
        for (int b = 0; b < d; b++) { dst[b] = row[C.prim[b]]; if (dst[b] > C.maxv[b]) C.maxv[b] = dst[b]; }
        C.nm++;
      }
    }
  }
  /* order multis: by sum of min(val, e) desc */
  if (C.nm > 1) {
    unsigned char tmp[MAXP];
    for (int x = 1; x < C.nm; x++) {
      unsigned char *rx = C.mv + (size_t)x * d; int sx = 0;
      for (int b = 0; b < d; b++) sx += rx[b];
      memcpy(tmp, rx, d);
      int y = x - 1;
      while (y >= 0) {
        unsigned char *ry = C.mv + (size_t)y * d; int sy = 0;
        for (int b = 0; b < d; b++) sy += ry[b];
        if (sy >= sx) break;
        memcpy(C.mv + (size_t)(y + 1) * d, ry, d); y--;
      }
      memcpy(C.mv + (size_t)(y + 1) * d, tmp, d);
    }
  }
  int rem[MAXP];
  for (int a = 0; a < d; a++) rem[a] = I->e[C.prim[a]];
  return cover_dfs(&C, 0, 0, rem);
}

/* exact h for the first d primes (with current choices), up to cap */
static int exact_h_partial(Inst *I, int d, int cap) {
  for (int K = 0; K <= cap; K++) if (coverable(I, d, K)) return K;
  return cap + 1;
}

static void apply_pat(Inst *I, int j, int k, int on) {
  for (int t = I->off[j][k]; t < I->off[j][k + 1]; t++)
    I->cur[(size_t)I->pos[j][t] * I->np + j] = on ? I->val[j][t] : 0;
}

/* R4 reflection: x -> -x-M-1 maps position i to M+1-i for all primes at once and
 * preserves h.  Keep the first prime's pattern only if its value sequence on
 * 1..M is lexicographically <= its reverse. */
static int canonical(Inst *I, int j, int k) {
  int M = I->M; int a = I->off[j][k], b = I->off[j][k + 1];
  static unsigned char *seq = NULL; static int cap = 0;
  if (cap < M + 2) { free(seq); cap = M + 2; seq = malloc(cap); }
  memset(seq, 0, M + 2);
  for (int t = a; t < b; t++) seq[I->pos[j][t]] = I->val[j][t];
  for (int i = 1; i <= M; i++) {
    int u = seq[i], v = seq[M + 1 - i];
    if (u < v) return 1;
    if (u > v) return 0;
  }
  return 1;
}

static int g_T;
static long long g_nodelimit = 0;   /* 0 = unlimited */
static int search_rec(Inst *I, int d) {
  int np = I->np;
  if (d > 0) {
    I->nodes++;
    if (g_nodelimit && I->nodes > g_nodelimit) { I->aborted = 1; return 1; }
    int K = g_T - 1 - I->rem[d];
    if (coverable(I, d, K)) return 0;           /* every completion has h <= T-1 */
    if (d == np) { I->leaves++; I->found = 1; memcpy(I->best_choice, I->choice, sizeof(I->choice)); return 1; }
  }
  int j = I->order[d];
  for (int k = 0; k < I->npat[j]; k++) {
    if (d == 0 && !canonical(I, j, k)) continue;   /* reflection symmetry R4 */
    I->choice[j] = k; apply_pat(I, j, k, 1);
    int r = search_rec(I, d + 1);
    apply_pat(I, j, k, 0);
    if (r) return 1;
  }
  return 0;
}

static void inst_init(Inst *I, int M, int np, const int *p, const int *e) {
  memset(I, 0, sizeof(*I));
  I->M = M; I->np = np;
  for (int j = 0; j < np; j++) { I->p[j] = p[j]; I->e[j] = e[j]; gen_patterns(I, j); }
  /* order: cmax desc, then npat asc */
  for (int j = 0; j < np; j++) I->order[j] = j;
  for (int a = 0; a < np; a++) for (int b = a + 1; b < np; b++) {
    int x = I->order[a], y = I->order[b];
    if (I->cmax[y] > I->cmax[x] || (I->cmax[y] == I->cmax[x] && I->npat[y] < I->npat[x])) { I->order[a] = y; I->order[b] = x; }
  }
  I->rem[np] = 0;
  for (int d = np - 1; d >= 0; d--) I->rem[d] = I->rem[d + 1] + I->cmax[I->order[d]];
  I->cur = calloc((size_t)(M + 1) * np, 1);
}

static void inst_free(Inst *I) {
  for (int j = 0; j < I->np; j++) { free(I->off[j]); free(I->pos[j]); free(I->val[j]); }
  free(I->cur);
}

/* returns 1 iff some window has h >= T (witness pattern choice in best_choice) */
static int exists_h_ge(Inst *I, int T) {
  g_T = T; I->found = 0; I->aborted = 0;
  if (I->rem[0] <= T - 1) return 0;   /* h <= sum cmax always */
  memset(I->cur, 0, (size_t)(I->M + 1) * I->np);
  int r = search_rec(I, 0);
  if (I->aborted) return -1;           /* node limit hit: undecided */
  return r;
}

/* factor helper */
static int factor_small(int n, int *ps, int *es) {
  int c = 0;
  for (int q = 2; (long long)q * q <= n; q++) if (n % q == 0) { int k = 0; while (n % q == 0) { n /= q; k++; } ps[c] = q; es[c] = k; c++; }
  if (n > 1) { ps[c] = n; es[c] = 1; c++; }
  return c;
}

/* build instance from a set A */
static void inst_from_set(Inst *I, const int *A, int n) {
  int P[MAXP], E[MAXP], np = 0, M = 0;
  for (int a = 0; a < n; a++) {
    if (A[a] > M) M = A[a];
    int ps[16], es[16]; int c = factor_small(A[a], ps, es);
    for (int t = 0; t < c; t++) {
      int f = -1; for (int j = 0; j < np; j++) if (P[j] == ps[t]) f = j;
      if (f < 0) { P[np] = ps[t]; E[np] = 0; f = np++; }
      E[f] += es[t];
    }
  }
  inst_init(I, M, np, P, E);
}

#endif
