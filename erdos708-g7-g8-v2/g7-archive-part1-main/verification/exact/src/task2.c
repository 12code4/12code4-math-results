/* task2: exhaustive check of max_{windows} h(A, I) over all n-sets A subset [2,M]
 * with max A = M, for M in [M0, M1].  Default n = 7.
 * h depends only on (P, M) (P = prod A), so distinct P per M are deduplicated.
 * Per M prints: #sets, #distinct P, #P needing search, max h (exact), runtime,
 * and one P attaining the max.
 * usage: task2 M0 M1 [n] [T_alarm]   (T_alarm: report any P with H >= T_alarm; default n+3)
 */
#include "hsolve.h"
#include <time.h>

static int NP;                 /* primes <= M */
static int PR[64];
static int fe[2048][64];       /* factor exponents of k over PR */
static Inst tmpl[64][96];      /* single-prime template (p index, e) */
static int tmpl_ok[64][96];

static void get_tmpl(int pi, int e, int M) {
  if (tmpl_ok[pi][e]) return;
  int p = PR[pi];
  Inst *T = &tmpl[pi][e];
  memset(T, 0, sizeof(*T));
  T->M = M; T->np = 1; T->p[0] = p; T->e[0] = e;
  gen_patterns(T, 0);
  tmpl_ok[pi][e] = 1;
}

static void clear_tmpl(void) {
  for (int a = 0; a < 64; a++) for (int b = 0; b < 96; b++) if (tmpl_ok[a][b]) {
    free(tmpl[a][b].off[0]); free(tmpl[a][b].pos[0]); free(tmpl[a][b].val[0]); tmpl_ok[a][b] = 0;
  }
}

/* hash set of exponent vectors */
typedef struct { uint64_t h; unsigned char key[64]; int used; } Slot;
static Slot *tab; static size_t tabcap, tabn;
static int keylen;
static uint64_t hkey(const unsigned char *k) { uint64_t h = 1469598103934665603ULL; for (int i = 0; i < keylen; i++) { h ^= k[i]; h *= 1099511628211ULL; } return h; }
static int insert(const unsigned char *k) {
  if (tabn * 2 >= tabcap) {
    size_t nc = tabcap ? tabcap * 2 : (1 << 20);
    Slot *nt = calloc(nc, sizeof(Slot));
    for (size_t i = 0; i < tabcap; i++) if (tab[i].used) {
      size_t j = tab[i].h & (nc - 1);
      while (nt[j].used) j = (j + 1) & (nc - 1);
      nt[j] = tab[i];
    }
    free(tab); tab = nt; tabcap = nc;
  }
  uint64_t h = hkey(k);
  size_t j = h & (tabcap - 1);
  while (tab[j].used) {
    if (tab[j].h == h && !memcmp(tab[j].key, k, keylen)) return 0;
    j = (j + 1) & (tabcap - 1);
  }
  tab[j].used = 1; tab[j].h = h; memcpy(tab[j].key, k, keylen); tabn++;
  return 1;
}

static int curmax, CM0, ORD;
static long long ndom; static int DOMI = 1;
static long long nsearch, nsets, ndistinct, nsdr;
static unsigned char bestkey[64];
static int alarmT;
static unsigned char *curbuf; static size_t curcap;
static long long totnodes;

static void process(const unsigned char *k, int M, const int *A, int n) {
  /* quick bound 1: greedy SDR (Hall with sorted floor(M/a) >= rank) => h <= n */
  int cnt[64], m = 0;
  for (int a = 0; a < n; a++) cnt[m++] = M / A[a];
  for (int a = 0; a < m; a++) for (int b = a + 1; b < m; b++) if (cnt[b] < cnt[a]) { int t = cnt[a]; cnt[a] = cnt[b]; cnt[b] = t; }
  int sdr = 1; for (int a = 0; a < m; a++) if (cnt[a] < a + 1) sdr = 0;
  if (sdr && curmax >= n) { nsdr++; return; }
  Inst I; memset(&I, 0, sizeof(I));
  I.M = M; int np = 0;
  int sumc = 0;
  for (int pi = 0; pi < NP; pi++) if (k[pi]) {
    get_tmpl(pi, k[pi], M);
    Inst *T = &tmpl[pi][k[pi]];
    I.p[np] = PR[pi]; I.e[np] = k[pi]; I.L[np] = T->L[0]; I.npat[np] = T->npat[0];
    I.off[np] = T->off[0]; I.pos[np] = T->pos[0]; I.val[np] = T->val[0]; I.cmax[np] = T->cmax[0];
    sumc += T->cmax[0]; np++;
  }
  I.np = np;
  if (sumc <= curmax) return;           /* H <= sum cmax <= curmax */
  for (int j = 0; j < np; j++) I.order[j] = j;
  for (int a = 0; a < np; a++) for (int b = a + 1; b < np; b++) {
    int x = I.order[a], y = I.order[b];
    int sw;
    if (ORD == 0) sw = (I.cmax[y] > I.cmax[x] || (I.cmax[y] == I.cmax[x] && I.npat[y] < I.npat[x]));
    else if (ORD == 1) sw = (I.npat[y] < I.npat[x]);
    else if (ORD == 2) sw = (I.npat[y] > I.npat[x]);
    else sw = ((double)I.cmax[y] / I.npat[y] > (double)I.cmax[x] / I.npat[x]);
    if (sw) { I.order[a] = y; I.order[b] = x; }
  }
  I.rem[np] = 0;
  for (int d = np - 1; d >= 0; d--) I.rem[d] = I.rem[d + 1] + I.cmax[I.order[d]];
  size_t need = (size_t)(M + 1) * np;
  if (need > curcap) { free(curbuf); curcap = need * 2; curbuf = malloc(curcap); }
  I.cur = curbuf;
  nsearch++;
  while (exists_h_ge(&I, curmax + 1)) {
    curmax++;
    memcpy(bestkey, k, keylen);
    if (curmax >= alarmT) {
      printf("ALARM: M=%d H>=%d for P =", M, curmax);
      for (int pi = 0; pi < NP; pi++) if (k[pi]) printf(" %d^%d", PR[pi], k[pi]);
      printf("  set:"); for (int a = 0; a < n; a++) printf(" %d", A[a]); printf("\n"); fflush(stdout);
    }
  }
  totnodes += I.nodes;
}

int main(int argc, char **argv) {
  int M0 = atoi(argv[1]), M1 = atoi(argv[2]);
  int n = argc > 3 ? atoi(argv[3]) : 7;
  alarmT = argc > 4 ? atoi(argv[4]) : n + 3;
  ORD = getenv("ORD") ? atoi(getenv("ORD")) : 0;
  DOMI = argc > 6 ? atoi(argv[6]) : 1;
  CM0 = argc > 5 ? atoi(argv[5]) : 0;   /* start threshold: searches T = CM0+1, ...; maxH reported as <=CM0 if never raised */
  printf("# n=%d, alarm at H>=%d\n# M sets distinctP searched maxH time_s example_P\n", n, alarmT);
  for (int M = M0; M <= M1; M++) {
    clock_t c0 = clock();
    NP = 0;
    for (int q = 2; q <= M; q++) { int pr = 1; for (int d = 2; d * d <= q; d++) if (q % d == 0) pr = 0; if (pr) PR[NP++] = q; }
    keylen = NP;
    for (int t = 1; t <= M; t++) { int r = t; for (int pi = 0; pi < NP; pi++) { int c = 0; while (r % PR[pi] == 0) { r /= PR[pi]; c++; } fe[t][pi] = c; } }
    free(tab); tab = NULL; tabcap = tabn = 0;
    curmax = CM0; memset(bestkey, 0, sizeof(bestkey)); nsearch = nsets = nsdr = ndom = 0; totnodes = 0;
    /* enumerate (n-1)-subsets of [2, M-1] */
    int r = n - 1, c[16];
    if (M - 2 < r) continue;
    for (int i = 0; i < r; i++) c[i] = 2 + i;
    unsigned char key[64];
    int A[16];
    while (1) {
      memset(key, 0, keylen);
      for (int pi = 0; pi < NP; pi++) key[pi] = (unsigned char)fe[M][pi];
      for (int i = 0; i < r; i++) for (int pi = 0; pi < NP; pi++) key[pi] += (unsigned char)fe[c[i]][pi];
      nsets++;
      /* dominance D1: if some a in A\{M} has a multiple ka <= M (k>=2) not in A, then
         A' = A - a + ka is a valid set with P | P', so H(P) <= H(P'): skip A. */
      int dom = 0;
      if (DOMI) {
        for (int i = 0; i < r && !dom; i++) for (int b = 2 * c[i]; b <= M; b += c[i]) {
          int in = (b == M); for (int t = 0; t < r && !in; t++) if (c[t] == b) in = 1;
          if (!in) { dom = 1; break; }
        }
      }
      if (dom) { ndom++; }
      else if (insert(key)) {
        for (int i = 0; i < r; i++) A[i] = c[i];
        A[r] = M;
        process(key, M, A, n);
      }
      int i = r - 1;
      while (i >= 0 && c[i] == M - 1 - (r - 1 - i)) i--;
      if (i < 0) break;
      c[i]++;
      for (int t = i + 1; t < r; t++) c[t] = c[t - 1] + 1;
    }
    ndistinct = tabn;
    printf("M=%d sets=%lld dominated=%lld undominated_distinctP=%lld searched=%lld maxH=%s%d time=%.2fs nodes=%lld P=", M, nsets, ndom, ndistinct, nsearch, (curmax == CM0 && CM0 > 0) ? "<=" : "", curmax,
           (double)(clock() - c0) / CLOCKS_PER_SEC, totnodes);
    for (int pi = 0; pi < NP; pi++) if (bestkey[pi]) printf("%d^%d.", PR[pi], bestkey[pi]);
    printf("\n"); fflush(stdout);
    clear_tmpl();
  }
  return 0;
}
