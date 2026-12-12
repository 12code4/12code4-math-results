// Referee min-weight up-set closure via Dinic max-flow in __int128.
// input (text): N M ; then N lines "W" (decimal, may be negative) ; then M lines "u v" (arc u->v, u finer, v coarser)
// output file: line1 "MAXFLOW <dec> NEED <dec>" ; then M lines with merge-arc flow (hex), then N lines "srcflow sinkflow" (hex)
// then a line "CUT k" and k node ids on the source side of the residual graph.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef __int128 i128;
static int N, M, S, T, E;
static int *head, *nxt, *to, *level, *cur, *q;
static i128 *cap;
static void addarc(int u, int v, i128 c) {
  to[E] = v; cap[E] = c; nxt[E] = head[u]; head[u] = E++;
  to[E] = u; cap[E] = 0; nxt[E] = head[v]; head[v] = E++;
}
static i128 parse(const char *s) {
  int neg = 0; i128 r = 0;
  if (*s == '-') { neg = 1; s++; }
  while (*s >= '0' && *s <= '9') { r = r * 10 + (*s - '0'); s++; }
  return neg ? -r : r;
}
static void pr(FILE *f, i128 x) {
  char buf[64]; int k = 0; int neg = x < 0; if (neg) x = -x;
  if (x == 0) buf[k++] = '0';
  while (x > 0) { buf[k++] = '0' + (int)(x % 10); x /= 10; }
  if (neg) fputc('-', f);
  while (k) fputc(buf[--k], f);
}
static int bfs(void) {
  for (int i = 0; i < N + 2; i++) level[i] = -1;
  int qh = 0, qt = 0; q[qt++] = S; level[S] = 0;
  while (qh < qt) { int u = q[qh++];
    for (int e = head[u]; e != -1; e = nxt[e]) if (cap[e] > 0 && level[to[e]] < 0) { level[to[e]] = level[u] + 1; q[qt++] = to[e]; } }
  return level[T] >= 0;
}
// iterative DFS with path stack
static int *pathE;
static i128 augment(void) {
  i128 total = 0;
  for (;;) {
    int depth = 0; int u = S;
    for (;;) {
      if (u == T) {
        i128 f = (i128)1 << 126;
        for (int i = 0; i < depth; i++) if (cap[pathE[i]] < f) f = cap[pathE[i]];
        for (int i = 0; i < depth; i++) { cap[pathE[i]] -= f; cap[pathE[i] ^ 1] += f; }
        total += f;
        depth = 0; u = S; continue;
      }
      int e;
      for (e = cur[u]; e != -1; e = nxt[e]) if (cap[e] > 0 && level[to[e]] == level[u] + 1) break;
      cur[u] = e;
      if (e == -1) {
        if (u == S) return total;
        level[u] = -1; // dead end
        depth--; u = to[pathE[depth] ^ 1];
        cur[u] = nxt[cur[u]];
        continue;
      }
      pathE[depth++] = e; u = to[e];
    }
  }
}
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); FILE *o = fopen(argv[2], "w");
  if (!f || !o) return 2;
  if (fscanf(f, "%d %d", &N, &M) != 2) return 3;
  S = N; T = N + 1;
  int maxE = 2 * (M + 2 * N) + 8;
  head = malloc(sizeof(int) * (N + 2)); nxt = malloc(sizeof(int) * maxE); to = malloc(sizeof(int) * maxE);
  cap = malloc(sizeof(i128) * maxE); level = malloc(sizeof(int) * (N + 2)); cur = malloc(sizeof(int) * (N + 2));
  q = malloc(sizeof(int) * (N + 2)); pathE = malloc(sizeof(int) * (N + 2));
  for (int i = 0; i < N + 2; i++) head[i] = -1;
  E = 0;
  i128 INF = (i128)1 << 125;
  i128 *W = malloc(sizeof(i128) * N);
  char buf[128];
  for (int i = 0; i < N; i++) { if (fscanf(f, "%127s", buf) != 1) return 4; W[i] = parse(buf); }
  int *au = malloc(sizeof(int) * M), *av = malloc(sizeof(int) * M);
  for (int i = 0; i < M; i++) { if (fscanf(f, "%d %d", &au[i], &av[i]) != 2) return 5; }
  for (int i = 0; i < M; i++) addarc(au[i], av[i], INF);           // arc 2i
  int base = E;
  i128 need = 0;
  for (int i = 0; i < N; i++) {                                     // arcs base+4i (src), base+4i+2 (sink)
    addarc(S, i, W[i] < 0 ? -W[i] : 0);
    addarc(i, T, W[i] > 0 ? W[i] : 0);
    if (W[i] < 0) need += -W[i];
  }
  i128 flow = 0;
  while (bfs()) { for (int i = 0; i < N + 2; i++) cur[i] = head[i]; flow += augment(); }
  fprintf(o, "MAXFLOW "); pr(o, flow); fprintf(o, " NEED "); pr(o, need); fprintf(o, "\n");
  for (int i = 0; i < M; i++) { pr(o, cap[2 * i + 1]); fputc('\n', o); }
  for (int i = 0; i < N; i++) { pr(o, cap[base + 4 * i + 1]); fputc(' ', o); pr(o, cap[base + 4 * i + 3]); fputc('\n', o); }
  // residual reachability from S
  bfs();
  int k = 0; for (int i = 0; i < N; i++) if (level[i] >= 0) k++;
  fprintf(o, "CUT %d\n", k);
  for (int i = 0; i < N; i++) if (level[i] >= 0) fprintf(o, "%d\n", i);
  fclose(o);
  return 0;
}
