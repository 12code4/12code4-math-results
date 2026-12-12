/* refB: independent implementation of the Theorem ZV subset DP (Entry 185; notes/g7-partb-lane3-2026-11-claude.md s2-3),
   written from the written statements only.  Elements are exponent vectors over NP primes.  The only access to the
   window is the floor oracle F(q) = a LOWER bound on #{t in I : q | t}  (real sets: floor(L/q); types: Lemma FL).
   Transitions (any subfamily is valid):
     base     g(|S|) for |S| <= 6 (optional, g = 1,2,4,5,6,8)
     ZK step  H(S-a) + max(1, kappa_W(r_S(a); H(S-a)))                   (Lemma ZK; W' caps: F(q_(i)) >= h+i)
     ZV step  H(S-a) + max(1, max_{0 != D <= v(r)} kappa_V(D, e(S)-D; H(S-a)))   (Lemma ZV)
     peel T   H(S-T) + min(kappa_W(prod T; H(S-T)), max_{0 != D <= v(prod T)} kappa_V(D, e(S)-D; H(S-T)))
              for T a proper subset of S, 2 <= |T| <= maxT                (Peeling Lemma / Lemma PV)
   kappa_V(G, E; h) = min over multisets of composite divisors q_1..q_s of G with prod q_i | G that are feasible
   (slack sig(q) = F(q) - c(q), c(q) = min(h, min_{p|q} floor(E_p / v_p(q))); sorted ascending sig_(i) >= i)
   of s + Omega(G / prod q_i).  kappa_W is the same with c(q) = h.
   Restricting pieces to divisors of G can only raise kappa, so it is sound. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define NP 7
#define SLCAP 12
typedef struct { unsigned char e[NP]; } vec;
typedef long (*floor_fn)(const unsigned char *q, void *ctx);

static floor_fn g_F; static void *g_ctx; static int g_ctrl = 0; /* negative control: +1 on every slack */
static const int GBASE[7] = {0, 1, 2, 4, 5, 6, 8};

/* ---------- memo for kappa ---------- */
typedef struct { unsigned char key[NP * 2 + 2]; unsigned char val; uint32_t gen; } ment;
#ifndef MEMOBITS
#define MEMOBITS 16
#endif
static ment *memo; static long memo_n; static uint32_t memo_gen = 0;
/* generation tags: clearing is O(1) */
static void memo_clear(void) { if (!memo) memo = calloc(1L << MEMOBITS, sizeof(ment)); memo_gen++; memo_n = 0; }
static uint64_t hkey(const unsigned char *k, int n) { uint64_t h = 1469598103934665603ULL; for (int i = 0; i < n; i++) { h ^= k[i]; h *= 1099511628211ULL; } return h; }

/* divisor table for one kappa call */
typedef struct { unsigned char e[NP]; int om; int sl; } piece;
static piece pcs[4096]; static int npcs;
static int best_save;
static int cnt_le[SLCAP + 1];

static int omega(const unsigned char *g) { int s = 0; for (int p = 0; p < NP; p++) s += g[p]; return s; }

static void dfs(int start, unsigned char *rem, int save, int npieces) {
  if (save > best_save) best_save = save;
  int orem = omega(rem);
  if (orem < 2) return;
  if (save + orem - 1 <= best_save) return;           /* each further piece saves <= Omega(q)-1 */
  for (int t = start; t < npcs; t++) {
    piece *q = &pcs[t]; int ok = 1;
    for (int p = 0; p < NP; p++) if (q->e[p] > rem[p]) { ok = 0; break; }
    if (!ok) continue;
    /* feasibility after adding: for every u >= sl: #(slack <= u) + 1 <= u */
    int s = q->sl; ok = 1;
    for (int u = s; u <= SLCAP; u++) if (cnt_le[u] + 1 > u) { ok = 0; break; }
    if (!ok) continue;
    for (int u = s; u <= SLCAP; u++) cnt_le[u]++;
    for (int p = 0; p < NP; p++) rem[p] -= q->e[p];
    dfs(t, rem, save + q->om - 1, npieces + 1);         /* multiset: allow t again */
    for (int p = 0; p < NP; p++) rem[p] += q->e[p];
    for (int u = s; u <= SLCAP; u++) cnt_le[u]--;
  }
}

/* E == NULL means W' (c(q) = h) */
static int kappa(const unsigned char *G, const unsigned char *E, int h) {
  unsigned char key[NP * 2 + 2]; int nomemo = 0;
  for (int p = 0; p < NP; p++) {
    key[p] = G[p];
    if (!E) key[NP + p] = 255;
    else { int cap = h * G[p]; if (cap > 250) nomemo = 1; key[NP + p] = (unsigned char)(G[p] ? (E[p] < cap ? E[p] : cap) : 0); }
  }
  if (h > 250) nomemo = 1;
  key[2 * NP] = (unsigned char)h; key[2 * NP + 1] = E ? 1 : 0;
  uint64_t hh = hkey(key, sizeof key); long mask = (1L << MEMOBITS) - 1; long pos = (long)(hh & mask);
  if (!nomemo) while (memo[pos].gen == memo_gen) { if (!memcmp(memo[pos].key, key, sizeof key)) return memo[pos].val; pos = (pos + 1) & mask; }
  /* enumerate composite divisors */
  npcs = 0; unsigned char d[NP];
  int lim[NP]; for (int p = 0; p < NP; p++) lim[p] = G[p];
  memset(d, 0, sizeof d);
  for (;;) {
    int om = omega(d);
    if (om >= 2) {
      long F = g_F(d, g_ctx);
      int c = h;
      if (E) for (int p = 0; p < NP; p++) if (d[p]) { int v = E[p] / d[p]; if (v < c) c = v; }
      long sl = F - c + g_ctrl;
      if (sl >= 1) { if (npcs >= 4096) { fprintf(stderr, "pcs overflow\n"); exit(2); } if (sl > SLCAP) sl = SLCAP; memcpy(pcs[npcs].e, d, NP); pcs[npcs].om = om; pcs[npcs].sl = (int)sl; npcs++; }
    }
    int p = 0; while (p < NP && d[p] == lim[p]) { d[p] = 0; p++; }
    if (p == NP) break; d[p]++;
  }
  best_save = 0; memset(cnt_le, 0, sizeof cnt_le);
  unsigned char rem[NP]; memcpy(rem, G, NP);
  dfs(0, rem, 0, 0);
  int val = omega(G) - best_save;
  if (!nomemo && memo_n < (1L << MEMOBITS) * 3 / 4) { memcpy(memo[pos].key, key, sizeof key); memo[pos].val = (unsigned char)val; memo[pos].gen = memo_gen; memo_n++; }
  return val;
}

/* max over the deficit box 0 != D <= B of kappa_V(D, eS - D; h); returns 0 if B == 0 */
static int boxmax(const unsigned char *B, const unsigned char *eS, int h) {
  unsigned char D[NP], E[NP]; memset(D, 0, NP); int best = 0;
  for (;;) {
    int p = 0; while (p < NP && D[p] == B[p]) { D[p] = 0; p++; }
    if (p == NP) break; D[p]++;
    for (int q = 0; q < NP; q++) E[q] = (unsigned char)(eS[q] - D[q]);
    int v = kappa(D, E, h); if (v > best) best = v;
  }
  return best;
}

typedef struct { int use_base, use_zk, use_zv, use_w, use_pv, maxT; } dpopt;

/* returns H(A); n <= 7 */
static int zvdp(int n, const vec *a, dpopt o, int *Hout) {
  int N = 1 << n; static int H[128]; static unsigned char eS[128][NP];
  for (int S = 0; S < N; S++) { memset(eS[S], 0, NP); for (int i = 0; i < n; i++) if (S >> i & 1) for (int p = 0; p < NP; p++) eS[S][p] += a[i].e[p]; }
  H[0] = 0;
  for (int S = 1; S < N; S++) {
    int sz = __builtin_popcount(S); int best = 1000;
    if (o.use_base && sz <= 6) best = GBASE[sz];
    for (int i = 0; i < n; i++) if (S >> i & 1) {
      int R = S & ~(1 << i); int h = H[R];
      unsigned char r[NP];
      for (int p = 0; p < NP; p++) r[p] = (a[i].e[p] && eS[R][p]) ? a[i].e[p] : 0;
      int cost = 1000;
      if (o.use_zk) { int k = kappa(r, NULL, h); int c = k > 1 ? k : 1; if (c < cost) cost = c; }
      if (o.use_zv) { int k = boxmax(r, eS[S], h); int c = k > 1 ? k : 1; if (c < cost) cost = c; }
      if (h + cost < best) best = h + cost;
    }
    if (o.maxT >= 2 && sz >= 3) {
      for (int T = (S - 1) & S; T > 0; T = (T - 1) & S) {
        int tz = __builtin_popcount(T); if (tz < 2 || tz > o.maxT) continue;
        int R = S & ~T; int h = H[R];
        unsigned char G[NP]; for (int p = 0; p < NP; p++) G[p] = (unsigned char)(eS[S][p] - eS[R][p]);
        int cost = 1000;
        if (o.use_w) { int k = kappa(G, NULL, h); if (k < cost) cost = k; }
        if (o.use_pv) { int k = boxmax(G, eS[S], h); if (k < cost) cost = k; }
        if (h + cost < best) best = h + cost;
      }
    }
    H[S] = best;
  }
  if (Hout) memcpy(Hout, H, N * sizeof(int));
  return H[N - 1];
}
