/* hmax: exact max over all windows of h(A, I) for one set A.
 * usage: hmax a1 a2 ... an      (prints max h, node counts, witness patterns)
 *        hmax -T t a1 ... an    (only decide whether some window has h >= t)
 */
#include "hsolve.h"
#include <time.h>

static void print_witness(Inst *I) {
  printf("WITNESS M=%d\n", I->M);
  for (int j = 0; j < I->np; j++) {
    int k = I->best_choice[j];
    printf("PRIME %d %d :", I->p[j], I->e[j]);
    for (int t = I->off[j][k]; t < I->off[j][k + 1]; t++) if (I->val[j][t]) printf(" %d:%d", I->pos[j][t], I->val[j][t]);
    printf("\n");
  }
}

int main(int argc, char **argv) {
  int T = -1, a0 = 1, S = 1;
  if (argc > 2 && !strcmp(argv[1], "-T")) { T = atoi(argv[2]); a0 = 3; }
  if (argc > 2 && !strcmp(argv[1], "-S")) { S = atoi(argv[2]); a0 = 3; }
  int A[64], n = 0;
  for (int a = a0; a < argc; a++) A[n++] = atoi(argv[a]);
  Inst I; inst_from_set(&I, A, n);
  printf("M=%d primes:", I.M);
  for (int j = 0; j < I.np; j++) printf(" %d^%d(L=%d,pat=%d,cmax=%d)", I.p[j], I.e[j], I.L[j], I.npat[j], I.cmax[j]);
  printf("\nsum cmax=%d\n", I.rem[0]);
  clock_t c0 = clock();
  if (T > 0) {
    int r = exists_h_ge(&I, T);
    printf("exists h>=%d: %s  nodes=%lld  time=%.2fs\n", T, r ? "YES" : "NO", I.nodes, (double)(clock() - c0) / CLOCKS_PER_SEC);
    if (r) print_witness(&I);
    return 0;
  }
  /* exact max: largest T with exists_h_ge(T) */
  /* -S s: caller asserts nothing; we search T = s, s+1, ... and require T = s to be YES
     (otherwise the answer is < s and we report MAXH < s). */
  int t = S; int lastw = 0; Inst W;
  (void)W;
  while (1) {
    I.nodes = 0;
    clock_t c1 = clock();
    int r = exists_h_ge(&I, t);
    printf("  T=%d: %s nodes=%lld time=%.2fs\n", t, r ? "YES" : "NO", I.nodes, (double)(clock() - c1) / CLOCKS_PER_SEC);
    fflush(stdout);
    if (!r) break;
    lastw = 1;
    if (t >= 2) print_witness(&I);
    t++;
  }
  (void)lastw;
  if (!lastw && S > 1) printf("MAXH < %d (T=%d was NO)\n", S, S);
  else printf("MAXH %d  total time=%.2fs\n", t - 1, (double)(clock() - c0) / CLOCKS_PER_SEC);
  inst_free(&I);
  return 0;
}
