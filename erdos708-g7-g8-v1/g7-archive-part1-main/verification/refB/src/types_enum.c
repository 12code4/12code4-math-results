/* refB: independent Gamma_2 type enumerator (written from the definition in notes/g7-largeM-2026-11-claude.md s3,
   Entry 196: 7 distinct elements (slot, s), slot = {i <= j} on k <= 4 band-prime labels, s in 1..6,
   all k labels used, every label in >= 3 elements; types up to relabelling).
   Canonical representative = lexicographically least sorted list of (i, j, s) over all relabellings
   (same convention as the lab, so that the files can be compared byte for byte with the manifest).
   Usage: types_enum OUTDIR   -> writes OUTDIR/types_c{0..7}.txt and prints counts. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { unsigned char k; unsigned char code[7]; } T;
static T *out; static long nout = 0, cap = 0;
static long labelled[5][8];
static int perms[24][4], nperm;
static int K, nitems, it_i[64], it_j[64], it_s[64];

static int cmpu(const void *a, const void *b) { return (int)*(const unsigned char *)a - (int)*(const unsigned char *)b; }
static unsigned char enc(int i, int j, int s) { if (i > j) { int t = i; i = j; j = t; } return (unsigned char)(i * 64 + j * 8 + s); }

static void genperms(int k) {
  nperm = 0; int p[4] = {0, 1, 2, 3};
  /* all permutations of 0..k-1 via Heap-free brute force */
  for (int a = 0; a < k; a++) for (int b = 0; b < k; b++) for (int c = 0; c < k; c++) for (int d = 0; d < k; d++) {
    int q[4] = {a, b, c, d}, used = 0, ok = 1;
    for (int t = 0; t < k; t++) { if (used >> q[t] & 1) ok = 0; used |= 1 << q[t]; }
    if (!ok) continue;
    for (int t = 0; t < k; t++) perms[nperm][t] = q[t];
    nperm++;
  }
  (void)p;
}

static int pick[7];
static void leaf(void) {
  int deg[4] = {0, 0, 0, 0};
  for (int t = 0; t < 7; t++) { int x = pick[t]; deg[it_i[x]]++; if (it_j[x] != it_i[x]) deg[it_j[x]]++; }
  for (int v = 0; v < K; v++) if (deg[v] < 3) return;   /* also forces every label used */
  int ncof = 0; for (int t = 0; t < 7; t++) if (it_s[pick[t]] >= 2) ncof++;
  labelled[K][ncof]++;
  unsigned char me[7], best[7], cur[7];
  for (int t = 0; t < 7; t++) me[t] = enc(it_i[pick[t]], it_j[pick[t]], it_s[pick[t]]);
  qsort(me, 7, 1, cmpu);
  memcpy(best, me, 7);
  for (int p = 0; p < nperm; p++) {
    for (int t = 0; t < 7; t++) { int x = pick[t]; cur[t] = enc(perms[p][it_i[x]], perms[p][it_j[x]], it_s[x]); }
    qsort(cur, 7, 1, cmpu);
    if (memcmp(cur, best, 7) < 0) memcpy(best, cur, 7);
  }
  if (memcmp(best, me, 7) != 0) return;       /* keep only the canonical labelled representative */
  if (nout == cap) { cap = cap ? 2 * cap : 1 << 20; out = realloc(out, cap * sizeof(T)); }
  out[nout].k = (unsigned char)K; memcpy(out[nout].code, me, 7); nout++;
}
static void rec(int start, int depth) {
  if (depth == 7) { leaf(); return; }
  for (int x = start; x <= nitems - (7 - depth); x++) { pick[depth] = x; rec(x + 1, depth + 1); }
}
static int cmpT(const void *a, const void *b) {
  const T *x = a, *y = b; if (x->k != y->k) return x->k - y->k; return memcmp(x->code, y->code, 7);
}
int main(int argc, char **argv) {
  const char *dir = argc > 1 ? argv[1] : ".";
  for (K = 1; K <= 4; K++) {
    genperms(K); nitems = 0;
    for (int i = 0; i < K; i++) for (int j = i; j < K; j++) for (int s = 1; s <= 6; s++) {
      it_i[nitems] = i; it_j[nitems] = j; it_s[nitems] = s; nitems++; }
    if (nitems >= 7) rec(0, 0);
  }
  qsort(out, nout, sizeof(T), cmpT);
  long cnt[8] = {0};
  for (long t = 0; t < nout; t++) { int c = 0; for (int q = 0; q < 7; q++) if ((out[t].code[q] & 7) >= 2) c++; cnt[c]++; }
  for (int c = 0; c < 8; c++) {
    char fn[512]; snprintf(fn, sizeof fn, "%s/types_c%d.txt", dir, c);
    FILE *f = fopen(fn, "w");
    fprintf(f, "# Gamma_2 canonical types with exactly %d cofactor elements: %ld (largeM_types_claude.gamma2_types)\n", c, cnt[c]);
    for (long t = 0; t < nout; t++) {
      int cc = 0; for (int q = 0; q < 7; q++) if ((out[t].code[q] & 7) >= 2) cc++;
      if (cc != c) continue;
      fprintf(f, "%d (", out[t].k);
      for (int q = 0; q < 7; q++) { int x = out[t].code[q];
        fprintf(f, "((%d, %d), %d)%s", x / 64, (x / 8) % 8, x % 8, q < 6 ? ", " : ""); }
      fprintf(f, ")\n");
    }
    fclose(f);
    printf("c %d types %ld\n", c, cnt[c]);
  }
  for (int k = 1; k <= 4; k++) for (int c = 0; c < 8; c++) printf("k %d c %d labelled %ld\n", k, c, labelled[k][c]);
  printf("TOTAL %ld\n", nout);
  return 0;
}
