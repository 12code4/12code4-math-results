/* celldp.c -- referee (machine 3): exact law of the boundary partition of a finite system of
 * independent random partitions ("cells"), by a frontier DP over cells, modulo several primes.
 *
 * A cell is a set of k vertices with a finite law on partitions of them (integer numerators,
 * common denominator implicit).  The connectivity partition of the union, restricted to the
 * boundary vertices, has law  N(pi)/D  with  N(pi) = sum over outcome tuples of the product of
 * numerators.  We output N(pi) mod q for each prime q; the caller reconstructs N(pi) by CRT.
 *
 * Generic: the lattice (cells = bonds or brute-force unit laws) and the reference (cores, pieces)
 * go through the same code.  Written from scratch for the referee; shares nothing with the lab's
 * glue_region.c / fcore_engine_m3.c / claude_indep_check.c.
 *
 * Input (text, whitespace separated):
 *   NV NB  b_0 .. b_{NB-1}                         vertices 0..NV-1, boundary in output order
 *   NC  then per cell:  k v_1..v_k m  then m times: r_1..r_k  W   (W decimal, >= 0)
 *   NP  q_1 .. q_NP                                 primes < 2^62
 * Output (stdout): per final state one line  "r_0 .. r_{NB-1} : N mod q_1 .. N mod q_NP"
 * Stats on stderr.
 *
 * State: active vertices occupy slots 0..MAXS-1; key = 5 bits per slot (31 = empty), labels
 * canonical (first appearance in slot order).  Boundary vertices never retire; any other vertex
 * retires after the last cell containing it.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
#define MAXS 25
#define EMPTY 31

static int NP;
static u64 Q[32];

/* ---------------- growable hash map key -> row of NP residues ---------------- */
typedef struct {
  u128 *keys;
  u64 *vals;
  size_t n, cap;     /* entries */
  int32_t *idx;      /* open addressing index, -1 = free */
  size_t isz;        /* power of 2 */
} Map;

static void map_init(Map *M, size_t cap) {
  M->n = 0; M->cap = cap < 16 ? 16 : cap;
  M->keys = malloc(M->cap * sizeof(u128));
  M->vals = malloc(M->cap * NP * sizeof(u64));
  M->isz = 16; while (M->isz < 2 * M->cap) M->isz <<= 1;
  M->idx = malloc(M->isz * sizeof(int32_t));
  memset(M->idx, 0xff, M->isz * sizeof(int32_t));
  if (!M->keys || !M->vals || !M->idx) { fprintf(stderr, "oom\n"); exit(2); }
}
static void map_free(Map *M) { free(M->keys); free(M->vals); free(M->idx); }
static inline size_t hsh(u128 k) {
  u64 a = (u64)k, b = (u64)(k >> 64);
  u64 h = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
  return (size_t)(h ^ (h >> 29));
}
static void map_rehash(Map *M) {
  M->isz <<= 1;
  free(M->idx);
  M->idx = malloc(M->isz * sizeof(int32_t));
  if (!M->idx) { fprintf(stderr, "oom\n"); exit(2); }
  memset(M->idx, 0xff, M->isz * sizeof(int32_t));
  for (size_t e = 0; e < M->n; e++) {
    size_t h = hsh(M->keys[e]) & (M->isz - 1);
    while (M->idx[h] >= 0) h = (h + 1) & (M->isz - 1);
    M->idx[h] = (int32_t)e;
  }
}
static u64 *map_get(Map *M, u128 k) {
  size_t h = hsh(k) & (M->isz - 1);
  while (M->idx[h] >= 0) {
    if (M->keys[M->idx[h]] == k) return M->vals + (size_t)M->idx[h] * NP;
    h = (h + 1) & (M->isz - 1);
  }
  if (M->n == M->cap) {
    M->cap *= 2;
    M->keys = realloc(M->keys, M->cap * sizeof(u128));
    M->vals = realloc(M->vals, M->cap * NP * sizeof(u64));
    if (!M->keys || !M->vals) { fprintf(stderr, "oom (cap %zu)\n", M->cap); exit(2); }
  }
  if (2 * (M->n + 1) > M->isz) { map_rehash(M); h = hsh(k) & (M->isz - 1); while (M->idx[h] >= 0) h = (h + 1) & (M->isz - 1); }
  M->idx[h] = (int32_t)M->n;
  M->keys[M->n] = k;
  u64 *v = M->vals + M->n * NP;
  memset(v, 0, NP * sizeof(u64));
  M->n++;
  return v;
}

static inline u64 mulmod(u64 a, u64 b, u64 q) { return (u64)(((u128)a * b) % q); }

static u64 decmod(const char *s, u64 q) {
  u64 r = 0;
  for (; *s; s++) {
    if (*s < '0' || *s > '9') { fprintf(stderr, "bad number %s\n", s); exit(2); }
    r = (u64)(((u128)r * 10 + (u64)(*s - '0')) % q);
  }
  return r;
}

static inline int getlab(u128 k, int s) { return (int)((k >> (5 * s)) & 31); }

int main(void) {
  int NV, NB;
  if (scanf("%d %d", &NV, &NB) != 2) return 2;
  int *bd = malloc(NB * sizeof(int));
  char *isb = calloc(NV, 1);
  for (int i = 0; i < NB; i++) { if (scanf("%d", &bd[i]) != 1) return 2; isb[bd[i]] = 1; }
  int NC;
  if (scanf("%d", &NC) != 1) return 2;
  int *ck = malloc(NC * sizeof(int)), **cv = malloc(NC * sizeof(int *)), *cm = malloc(NC * sizeof(int));
  int **cr = malloc(NC * sizeof(int *));
  char ***cw = malloc(NC * sizeof(char **));
  static char buf[4096];
  for (int c = 0; c < NC; c++) {
    if (scanf("%d", &ck[c]) != 1) return 2;
    cv[c] = malloc(ck[c] * sizeof(int));
    for (int i = 0; i < ck[c]; i++) if (scanf("%d", &cv[c][i]) != 1) return 2;
    if (scanf("%d", &cm[c]) != 1) return 2;
    cr[c] = malloc((size_t)cm[c] * ck[c] * sizeof(int));
    cw[c] = malloc(cm[c] * sizeof(char *));
    for (int o = 0; o < cm[c]; o++) {
      for (int i = 0; i < ck[c]; i++) if (scanf("%d", &cr[c][o * ck[c] + i]) != 1) return 2;
      if (scanf("%4095s", buf) != 1) return 2;
      cw[c][o] = strdup(buf);
    }
  }
  if (scanf("%d", &NP) != 1 || NP < 1 || NP > 32) return 2;
  for (int i = 0; i < NP; i++) if (scanf("%lu", &Q[i]) != 1) return 2;

  /* last use of each vertex */
  int *last = malloc(NV * sizeof(int));
  for (int v = 0; v < NV; v++) last[v] = -1;
  for (int c = 0; c < NC; c++) for (int i = 0; i < ck[c]; i++) last[cv[c][i]] = c;
  for (int i = 0; i < NB; i++) if (last[bd[i]] < 0) { fprintf(stderr, "boundary vertex in no cell\n"); return 2; }

  int *slot = malloc(NV * sizeof(int));
  for (int v = 0; v < NV; v++) slot[v] = -1;
  int used[MAXS] = {0};

  Map cur, nxt;
  map_init(&cur, 16);
  u128 empty = 0;
  for (int s = 0; s < MAXS; s++) empty |= (u128)EMPTY << (5 * s);
  { u64 *v = map_get(&cur, empty); for (int i = 0; i < NP; i++) v[i] = 1 % Q[i]; }

  u64 *wres = NULL; int wcap = 0;
  int maxact = 0; size_t peak = 1;
  for (int c = 0; c < NC; c++) {
    int k = ck[c], m = cm[c];
    int sl[64], isnew[64], retire[64];
    for (int i = 0; i < k; i++) {
      int v = cv[c][i];
      isnew[i] = 0;
      if (slot[v] < 0) {
        int s = 0; while (s < MAXS && used[s]) s++;
        if (s == MAXS) { fprintf(stderr, "too many active vertices\n"); return 3; }
        used[s] = 1; slot[v] = s; isnew[i] = 1;
      }
      sl[i] = slot[v];
      retire[i] = (last[v] == c && !isb[v]);
    }
    int act = 0; for (int s = 0; s < MAXS; s++) act += used[s];
    if (act > maxact) maxact = act;
    if (m > wcap) { wcap = m; wres = realloc(wres, (size_t)wcap * NP * sizeof(u64)); }
    for (int o = 0; o < m; o++) for (int i = 0; i < NP; i++) wres[(size_t)o * NP + i] = decmod(cw[c][o], Q[i]);
    map_init(&nxt, cur.n * 2 + 16);
    for (size_t e = 0; e < cur.n; e++) {
      u128 key = cur.keys[e];
      const u64 *val = cur.vals + e * NP;
      int lab[MAXS];
      for (int s = 0; s < MAXS; s++) lab[s] = getlab(key, s);
      int fresh = 32;
      for (int i = 0; i < k; i++) if (isnew[i]) { if (lab[sl[i]] != EMPTY) { fprintf(stderr, "slot clash\n"); return 3; } lab[sl[i]] = fresh++; }
      for (int o = 0; o < m; o++) {
        int par[64];
        for (int l = 0; l < 64; l++) par[l] = l;
        const int *r = cr[c] + o * k;
        for (int i = 0; i < k; i++)
          for (int j = 0; j < i; j++)
            if (r[i] == r[j]) {
              int a = lab[sl[i]], b = lab[sl[j]];
              while (par[a] != a) a = par[a];
              while (par[b] != b) b = par[b];
              if (a != b) par[a] = b;
            }
        int t[MAXS];
        for (int s = 0; s < MAXS; s++) {
          int a = lab[s];
          if (a == EMPTY) { t[s] = EMPTY; continue; }
          while (par[a] != a) a = par[a];
          t[s] = a;
        }
        for (int i = 0; i < k; i++) if (retire[i]) t[sl[i]] = EMPTY;
        int map[64]; for (int l = 0; l < 64; l++) map[l] = -1;
        int nl = 0; u128 nk = 0;
        for (int s = 0; s < MAXS; s++) {
          int a = t[s], b;
          if (a == EMPTY) b = EMPTY;
          else { if (map[a] < 0) map[a] = nl++; b = map[a]; }
          if (nl > 30) { fprintf(stderr, "too many blocks\n"); return 3; }
          nk |= (u128)b << (5 * s);
        }
        u64 *dst = map_get(&nxt, nk);
        const u64 *w = wres + (size_t)o * NP;
        for (int i = 0; i < NP; i++) dst[i] = (dst[i] + mulmod(w[i], val[i], Q[i])) % Q[i];
      }
    }
    map_free(&cur);
    cur = nxt;
    if (cur.n > peak) peak = cur.n;
    for (int i = 0; i < k; i++) if (retire[i]) { used[sl[i]] = 0; slot[cv[c][i]] = -1; }
    fprintf(stderr, "  cell %d (k=%d, m=%d): %zu states, %d active slots\n", c, k, m, cur.n, act);
  }
  /* only boundary vertices may remain */
  for (int v = 0; v < NV; v++) if (slot[v] >= 0 && !isb[v]) { fprintf(stderr, "non-boundary vertex left active\n"); return 3; }
  for (int i = 0; i < NB; i++) if (slot[bd[i]] < 0) { fprintf(stderr, "boundary vertex lost\n"); return 3; }
  for (size_t e = 0; e < cur.n; e++) {
    int lab[64], map[64], nl = 0;
    for (int l = 0; l < 64; l++) map[l] = -1;
    for (int i = 0; i < NB; i++) {
      int a = getlab(cur.keys[e], slot[bd[i]]);
      if (map[a] < 0) map[a] = nl++;
      lab[i] = map[a];
    }
    for (int i = 0; i < NB; i++) printf("%d ", lab[i]);
    printf(":");
    for (int i = 0; i < NP; i++) printf(" %lu", cur.vals[e * NP + i]);
    printf("\n");
  }
  fprintf(stderr, "final %zu states, peak %zu, max active %d\n", cur.n, peak, maxact);
  return 0;
}
