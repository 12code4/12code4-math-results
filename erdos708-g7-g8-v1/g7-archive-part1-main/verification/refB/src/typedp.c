/* refB: type DP for Gamma_2 (Lemma TY + Lemma FL), written from notes/g7-largeM-2026-11-claude.md s3.
   Primes: index 0,1,2 = 2,3,5; 3..6 = band labels 0..3.  Floors (Lemma FL, valid for M >= 7*sigma1^2):
     >= 3 band units: 0;  two units on slot (i,j): floor(k_ij / c);  one unit: floor(sigma1 / c);  none: floor(7 sigma1^2 / c),
   c = 5-smooth part of the piece.  Root floors: k_ij = max cofactor on slot (i,j) (s p_i p_j <= M), 0 on unused slots.
   Staged: stage 0 no peels; 1 pairs; 2 |T|<=3; 3 |T|<=4.  Output per type: idx code H0 stage  (code = H if <= 9, R else).
   Usage: typedp TYPEFILE SIGMA1 [STRIDE OFFSET] [nobase] [zvonly|zkonly] */
#include "zvdp.h"

static int K[4][4]; static long SIG1;
static long F_type(const unsigned char *q, void *ctx) {
  (void)ctx; int u = q[3] + q[4] + q[5] + q[6];
  long c = 1; for (int t = 0; t < q[0]; t++) c *= 2; for (int t = 0; t < q[1]; t++) c *= 3; for (int t = 0; t < q[2]; t++) c *= 5;
  if (u >= 3) return 0;
  if (u == 2) { int i = -1, j = -1;
    for (int b = 0; b < 4; b++) { if (q[3 + b] == 2) { i = j = b; } else if (q[3 + b] == 1) { if (i < 0) i = b; else j = b; } }
    return K[i][j] / c; }
  if (u == 1) return SIG1 / c;
  return 7 * SIG1 * SIG1 / c;
}
static const int SMALL[7][3] = {{0,0,0},{0,0,0},{1,0,0},{0,1,0},{2,0,0},{0,0,1},{1,1,0}};

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
  FILE *f = fopen(argv[1], "r"); SIG1 = atol(argv[2]);
  long stride = argc > 4 ? atol(argv[3]) : 1, off = argc > 4 ? atol(argv[4]) : 0;
  int base = 1, zk = 1, zv = 1;
  for (int t = 3; t < argc; t++) { if (!strcmp(argv[t], "nobase")) base = 0; if (!strcmp(argv[t], "zvonly")) zk = 0; if (!strcmp(argv[t], "zkonly")) zv = 0; }
  g_F = F_type; g_ctx = NULL;
  char line[1024]; long idx = -1; long hist[12][5]; memset(hist, 0, sizeof hist); long nfail = 0, n = 0;
  while (fgets(line, sizeof line, f)) {
    if (line[0] == '#') continue;
    idx++;
    if (idx % stride != off) continue;
    int k; char *p = line; k = atoi(p);
    vec a[7]; memset(a, 0, sizeof a); memset(K, 0, sizeof K);
    int ne = 0; p = strchr(p, '(') + 1;
    while (ne < 7) { int i, j, s; p = strstr(p, "(("); if (!p) break;
      if (sscanf(p, "((%d, %d), %d)", &i, &j, &s) != 3) break; p += 2;
      a[ne].e[0] = SMALL[s][0]; a[ne].e[1] = SMALL[s][1]; a[ne].e[2] = SMALL[s][2];
      a[ne].e[3 + i]++; a[ne].e[3 + j]++;
      if (s > K[i][j]) K[i][j] = K[j][i] = s;
      ne++; }
    if (ne != 7) { fprintf(stderr, "parse error at %ld\n", idx); return 2; }
    (void)k;
    int H0 = 0, Hf = 99, st;
    for (st = 0; st < 4; st++) {
      memo_clear();
      dpopt o = {base, zk, zv, 1, 1, st == 0 ? 0 : st + 1};
      int H = zvdp(7, a, o, NULL);
      if (st == 0) H0 = H;
      if (H <= 9) { Hf = H; break; }
    }
    n++;
    if (Hf <= 9) { printf("%ld %d %d %d\n", idx, Hf, H0, st); hist[Hf][st]++; }
    else { printf("%ld R %d 4\n", idx, H0); nfail++; }
  }
  printf("# SUMMARY file %s sigma1 %ld types %ld root_fail %ld base %d zk %d zv %d", argv[1], SIG1, n, nfail, base, zk, zv);
  for (int h = 0; h < 10; h++) for (int s = 0; s < 4; s++) if (hist[h][s]) printf(" %d:%d=%ld", h, s, hist[h][s]);
  printf("\n");
  return 0;
}
