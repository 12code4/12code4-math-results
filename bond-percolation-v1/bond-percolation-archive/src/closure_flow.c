/* closure_flow.c -- minimum-weight closed set (Picard 1976) via Dinic max-flow, int64 capacities.
 * Helper for kagome_regions.py (Task C1).  Same network as kagome_regions.PyClosure.
 *
 * Problem: minimise sum_{x in U} W[x] over sets U closed under the arcs lo[k] -> hi[k]
 * (x in U => y in U).  Network: S -> x with capacity -W[x] if W[x] < 0; x -> T with capacity
 * W[x] if W[x] > 0; lo[k] -> hi[k] with capacity INF = possum + 1, possum = sum_{W<0} -W.
 * Then  min_U sum_U W = maxflow - possum, and the source side of the final residual graph is a
 * minimiser.  The Python caller re-verifies every answer exactly (flow conservation/capacities if
 * maxflow == possum, closedness and weight of the returned set otherwise), so a bug here can
 * only cause a reported error, never a wrong certificate.
 *
 * Usage:  closure_flow graph.bin weights.bin out.bin
 *   graph.bin   : int64 N, int64 M, int32 lo[M], int32 hi[M]
 *   weights.bin : int64 W[N]
 *   out.bin     : int64 maxflow, int64 possum, int64 flow[M] (on the arcs lo->hi), uint8 side[N]
 * Build:  gcc -O2 -o problems/percolation-pc/src/closure_flow problems/percolation-pc/src/closure_flow.c
 * Memory: about 32 bytes per arc (M + 2N arcs).  NC(14): M = 30 421 755 -> about 1.2 GB.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef int64_t i64;

static void die(const char *m) { fprintf(stderr, "closure_flow: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void rd(void *p, size_t sz, size_t n, FILE *f) { if (fread(p, sz, n, f) != n) die("short read"); }
static void wr(const void *p, size_t sz, size_t n, FILE *f) { if (fwrite(p, sz, n, f) != n) die("short write"); }

int main(int argc, char **argv) {
    if (argc != 4) die("usage: closure_flow graph.bin weights.bin out.bin");
    FILE *f = fopen(argv[1], "rb");
    if (!f) die("cannot open graph file");
    i64 hdr[2];
    rd(hdr, 8, 2, f);
    const i64 N = hdr[0], M = hdr[1];
    if (N <= 0 || M < 0 || N > 2000000000LL) die("bad header");
    int32_t *lo = xmalloc((size_t)M * 4), *hi = xmalloc((size_t)M * 4);
    rd(lo, 4, (size_t)M, f);
    rd(hi, 4, (size_t)M, f);
    fclose(f);
    f = fopen(argv[2], "rb");
    if (!f) die("cannot open weights file");
    i64 *W = xmalloc((size_t)N * 8);
    rd(W, 8, (size_t)N, f);
    fclose(f);

    const i64 S = N, T = N + 1, V = N + 2;
    const i64 E = M + 2 * N;            /* arcs: covers, then S->x, then x->T (all x) */
    const i64 A2 = 2 * E;               /* residual arcs: 2e forward, 2e+1 backward */
    if (A2 >= 4294967295LL) die("too many arcs for 32-bit adjacency");
    i64 possum = 0;
    for (i64 x = 0; x < N; x++) {
        if (W[x] < -(INT64_MAX / 4) || W[x] > INT64_MAX / 4) die("weight out of range");
        if (W[x] < 0) possum -= W[x];
        if (possum > INT64_MAX / 4) die("weights too large");
    }
    const i64 INF = possum + 1;
    int32_t *to = xmalloc((size_t)A2 * 4);
    i64 *cap = xmalloc((size_t)A2 * 8);
    for (i64 k = 0; k < M; k++) {
        if (lo[k] < 0 || lo[k] >= N || hi[k] < 0 || hi[k] >= N) die("arc endpoint out of range");
        to[2 * k] = hi[k]; to[2 * k + 1] = lo[k];
        cap[2 * k] = INF;  cap[2 * k + 1] = 0;
    }
    for (i64 x = 0; x < N; x++) {
        i64 e = M + x;                  /* S -> x */
        to[2 * e] = (int32_t)x; to[2 * e + 1] = (int32_t)S;
        cap[2 * e] = W[x] < 0 ? -W[x] : 0; cap[2 * e + 1] = 0;
        e = M + N + x;                  /* x -> T */
        to[2 * e] = (int32_t)T; to[2 * e + 1] = (int32_t)x;
        cap[2 * e] = W[x] > 0 ? W[x] : 0; cap[2 * e + 1] = 0;
    }
    /* CSR adjacency by tail; tail(a) = to[a ^ 1] */
    i64 *start = xmalloc((size_t)(V + 1) * 8);
    memset(start, 0, (size_t)(V + 1) * 8);
    for (i64 a = 0; a < A2; a++) start[to[a ^ 1] + 1]++;
    for (i64 v = 0; v < V; v++) start[v + 1] += start[v];
    uint32_t *adj = xmalloc((size_t)A2 * 4);
    i64 *fill = xmalloc((size_t)V * 8);
    memcpy(fill, start, (size_t)V * 8);
    for (i64 a = 0; a < A2; a++) adj[fill[to[a ^ 1]]++] = (uint32_t)a;
    free(fill);

    int32_t *level = xmalloc((size_t)V * 4);
    i64 *it = xmalloc((size_t)V * 8);
    int32_t *q = xmalloc((size_t)V * 4);
    i64 *path = xmalloc((size_t)(V + 1) * 8);
    i64 flow = 0, phases = 0, augs = 0;
    for (;;) {
        for (i64 v = 0; v < V; v++) level[v] = -1;
        i64 qh = 0, qt = 0;
        level[S] = 0;
        q[qt++] = (int32_t)S;
        while (qh < qt) {
            i64 u = q[qh++];
            for (i64 p = start[u]; p < start[u + 1]; p++) {
                i64 a = adj[p];
                if (cap[a] > 0 && level[to[a]] < 0) {
                    level[to[a]] = level[u] + 1;
                    q[qt++] = to[a];
                }
            }
        }
        if (level[T] < 0) break;        /* level[] now marks the residual source side */
        phases++;
        memcpy(it, start, (size_t)V * 8);
        for (;;) {                      /* blocking flow by repeated DFS from S */
            i64 depth = 0, u = S;
            int found = 0;
            for (;;) {
                if (u == T) { found = 1; break; }
                i64 p = it[u];
                const i64 end = start[u + 1];
                const int32_t want = level[u] + 1;
                while (p < end) {
                    i64 a = adj[p];
                    if (cap[a] > 0 && level[to[a]] == want) break;
                    p++;
                }
                it[u] = p;
                if (p < end) {
                    i64 a = adj[p];
                    path[depth++] = a;
                    u = to[a];
                } else {
                    if (u == S) break;
                    level[u] = -2;      /* dead end in this phase */
                    i64 a = path[--depth];
                    u = to[a ^ 1];
                    it[u]++;
                }
            }
            if (!found) break;
            i64 fmin = INF;
            for (i64 i = 0; i < depth; i++) if (cap[path[i]] < fmin) fmin = cap[path[i]];
            for (i64 i = 0; i < depth; i++) { cap[path[i]] -= fmin; cap[path[i] ^ 1] += fmin; }
            flow += fmin;
            augs++;
        }
    }
    FILE *o = fopen(argv[3], "wb");
    if (!o) die("cannot open output file");
    i64 h2[2] = {flow, possum};
    wr(h2, 8, 2, o);
    i64 *fl = xmalloc((size_t)(M ? M : 1) * 8);
    for (i64 k = 0; k < M; k++) fl[k] = INF - cap[2 * k];
    wr(fl, 8, (size_t)M, o);
    uint8_t *side = xmalloc((size_t)N);
    for (i64 x = 0; x < N; x++) side[x] = level[x] >= 0;
    wr(side, 1, (size_t)N, o);
    fclose(o);
    fprintf(stderr, "closure_flow: N=%lld M=%lld maxflow=%lld possum=%lld phases=%lld augs=%lld\n",
            (long long)N, (long long)M, (long long)flow, (long long)possum, (long long)phases,
            (long long)augs);
    return 0;
}
