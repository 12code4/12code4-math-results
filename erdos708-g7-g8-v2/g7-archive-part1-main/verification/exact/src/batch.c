/* batch: read lines "T1,T2,... nodelimit a1 a2 ... an" from stdin; for each
 * threshold T decide whether some window has h(A, I) >= T (exact, all windows).
 * Output per line: "A=<set> M=.. T=..:YES|NO|UNK(nodes) ..." and for YES a witness
 * block (WITNESS/PRIME lines, consumable by witness.py).
 * With option -stop: stop testing larger T after the first NO.
 */
#include "hsolve.h"
#include <time.h>

int main(int argc, char **argv) {
  int stop = argc > 1 && !strcmp(argv[1], "-stop");
  char line[1 << 16];
  while (fgets(line, sizeof line, stdin)) {
    if (line[0] == '#' || line[0] == '\n') continue;
    char *tok = strtok(line, " \t\n");
    if (!tok) continue;
    int Ts[16], nT = 0;
    char tb[256]; strncpy(tb, tok, 255); tb[255] = 0;
    for (char *q = strtok(tb, ","); q; q = strtok(NULL, ",")) Ts[nT++] = atoi(q);
    /* strtok state was reused: re-tokenize remainder */
    char *rest = line + strlen(tok) + 1;
    long long lim = strtoll(strtok(rest, " \t\n"), NULL, 10);
    int A[64], n = 0;
    for (char *q = strtok(NULL, " \t\n"); q; q = strtok(NULL, " \t\n")) A[n++] = atoi(q);
    Inst I; inst_from_set(&I, A, n);
    printf("A=");
    for (int a = 0; a < n; a++) printf("%d%s", A[a], a + 1 < n ? "," : "");
    printf(" M=%d sumcmax=%d", I.M, I.rem[0]);
    int lastyes = -1;
    static char wit[1 << 20]; wit[0] = 0;
    for (int t = 0; t < nT; t++) {
      g_nodelimit = lim; I.nodes = 0;
      clock_t c0 = clock();
      int r = exists_h_ge(&I, Ts[t]);
      printf(" T%d:%s(%lld,%.2fs)", Ts[t], r == 1 ? "YES" : r == 0 ? "NO" : "UNK", I.nodes, (double)(clock() - c0) / CLOCKS_PER_SEC);
      if (r == 1) {
        lastyes = Ts[t];
        int o = sprintf(wit, "WITNESS M=%d T=%d\n", I.M, Ts[t]);
        for (int j = 0; j < I.np; j++) {
          int k = I.best_choice[j];
          o += sprintf(wit + o, "PRIME %d %d :", I.p[j], I.e[j]);
          for (int u = I.off[j][k]; u < I.off[j][k + 1] && o < (1 << 20) - 64; u++) if (I.val[j][u]) o += sprintf(wit + o, " %d:%d", I.pos[j][u], I.val[j][u]);
          o += sprintf(wit + o, "\n");
        }
      }
      if (r == 0 && stop) break;
    }
    printf("\n");
    if (lastyes >= 0 && getenv("WIT")) fputs(wit, stdout);
    fflush(stdout);
    inst_free(&I);
  }
  return 0;
}
