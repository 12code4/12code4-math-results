/* dinic.c -- referee (machine 3): integer max-flow for the up-set certificate (written from scratch).
 *
 * Input file (binary, little endian): int64 N, int64 M, int64 bottom, int64 W[N], int32 arcs[2M]
 * (arc u->v means u is finer than v).  Network: s -> x (cap -W_x) for W_x < 0, x -> t (cap W_x)
 * for W_x > 0, x != bottom; every arc u -> v has capacity INF.
 * max-flow == sum_{x != bottom, W_x < 0} (-W_x)  <=>  min over up-sets U not containing bottom of
 * sum_U W >= 0 (max-flow/min-cut; cut = sum_{neg} |W| + min_U sum_U W).
 * Output file (binary): int64 maxflow, int64 demand, int64 flow[M] on the poset arcs,
 * uint8 reach[N] (residual reachability from s = the minimising up-set when infeasible).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef int64_t i64;
static int *to, *nxt_, *head, *lvl, *it, *q;
static i64 *cap;
static int ne = 0;

static void add(int u, int v, i64 c) {
  to[ne] = v; cap[ne] = c; nxt_[ne] = head[u]; head[u] = ne++;
  to[ne] = u; cap[ne] = 0; nxt_[ne] = head[v]; head[v] = ne++;
}

static int bfs(int s, int t, int n) {
  for (int i = 0; i < n; i++) lvl[i] = -1;
  int qh = 0, qt = 0; q[qt++] = s; lvl[s] = 0;
  while (qh < qt) {
    int u = q[qh++];
    for (int e = head[u]; e >= 0; e = nxt_[e])
      if (cap[e] > 0 && lvl[to[e]] < 0) { lvl[to[e]] = lvl[u] + 1; q[qt++] = to[e]; }
  }
  return lvl[t] >= 0;
}

static i64 dfs(int u, int t, i64 f) {
  if (u == t) return f;
  for (; it[u] >= 0; it[u] = nxt_[it[u]]) {
    int e = it[u], v = to[e];
    if (cap[e] > 0 && lvl[v] == lvl[u] + 1) {
      i64 d = dfs(v, t, f < cap[e] ? f : cap[e]);
      if (d > 0) { cap[e] -= d; cap[e ^ 1] += d; return d; }
    }
  }
  return 0;
}

int main(int argc, char **argv) {
  if (argc != 3) { fprintf(stderr, "usage: dinic IN OUT\n"); return 2; }
  FILE *f = fopen(argv[1], "rb");
  i64 hdr[3];
  if (!f || fread(hdr, 8, 3, f) != 3) return 2;
  i64 N = hdr[0], M = hdr[1], bot = hdr[2];
  i64 *W = malloc(N * 8);
  int *arc = malloc(2 * M * 4);
  if (fread(W, 8, N, f) != (size_t)N || fread(arc, 4, 2 * M, f) != (size_t)(2 * M)) return 2;
  fclose(f);
  int n = (int)N + 2, s = (int)N, t = (int)N + 1;
  i64 E = 2 * (M + N);
  to = malloc(E * 4); nxt_ = malloc(E * 4); cap = malloc(E * 8);
  head = malloc(n * 4); lvl = malloc(n * 4); it = malloc(n * 4); q = malloc(n * 4);
  for (int i = 0; i < n; i++) head[i] = -1;
  const i64 INF = (i64)1 << 62;
  i64 demand = 0;
  for (i64 a = 0; a < M; a++) {
    if (arc[2 * a] < 0 || arc[2 * a] >= N || arc[2 * a + 1] < 0 || arc[2 * a + 1] >= N) return 2;
    add(arc[2 * a], arc[2 * a + 1], INF);          /* edge index 2a */
  }
  for (i64 x = 0; x < N; x++) {
    if (x == bot) continue;
    if (W[x] < 0) { add(s, (int)x, -W[x]); demand += -W[x]; }
    else if (W[x] > 0) add((int)x, t, W[x]);
  }
  i64 flow = 0; int ph = 0;
  while (bfs(s, t, n)) {
    ph++;
    for (int i = 0; i < n; i++) it[i] = head[i];
    i64 d;
    while ((d = dfs(s, t, INF)) > 0) flow += d;
  }
  fprintf(stderr, "dinic: %d phases, maxflow %ld, demand %ld\n", ph, (long)flow, (long)demand);
  /* residual reachability from s (last bfs) */
  bfs(s, t, n);
  FILE *g = fopen(argv[2], "wb");
  fwrite(&flow, 8, 1, g); fwrite(&demand, 8, 1, g);
  for (i64 a = 0; a < M; a++) { i64 fl = INF - cap[2 * a]; fwrite(&fl, 8, 1, g); }
  for (i64 x = 0; x < N; x++) { uint8_t r = lvl[x] >= 0; fwrite(&r, 1, 1, g); }
  fclose(g);
  return 0;
}
