/* fcore_engine_m3.c -- low-memory gluing DP + adjoint + in-memory closure max-flow server
 * for the (4,6,12) region-F free-core-law search (notes/4612-upper-m3-2026-11-claude.md).
 *
 * Same tile-gluing algorithm and state numbering as glue_region.c (and kagome_regions.glue):
 * states numbered by first appearance, states outer, tile partitions inner.  Differences:
 *   * the stage maps O_j[s*nT + t] are stored BIT-PACKED with width ceil(log2(nout_j)) (two passes
 *     per stage: the first only numbers the states), so region F fits in ~0.4 GB;
 *   * the forward float pass keeps all stage vectors, and an ADJOINT pass returns, for a weight
 *     vector g on the final states, the gradient of  g . v_final  with respect to every tile
 *     vector (exact reverse-mode differentiation of the multilinear gluing map);
 *   * a Picard-closure max-flow (Dinic, int64, identical network to closure_flow.c) over a poset
 *     whose arcs are sent once on stdin.
 * Nothing here is trusted by a certificate: the Python caller checks realised partitions against
 * NC(n), reconstructs exact laws by CRT and re-checks that they sum to the denominator, and
 * verifies every max-flow in exact integer arithmetic before claiming anything.
 *
 * Usage: fcore_engine_m3 spec.bin final.bin      (spec/final formats as glue_region.c)
 * stdin commands (int64 cmd, native endianness):
 *   1 float fwd : double t_j[nparts_j] for every tile          -> double v_final[nfinal]
 *   2 mod fwd   : uint64 q; uint64 t_j[nparts_j] for every tile -> uint64 v_final[nfinal] (mod q)
 *   3 adjoint   : double g[nfinal] (uses the vectors of the LAST float fwd) -> double tbar_j[...] all tiles
 *   5 set poset : int64 N, int64 M, int32 lo[M], int32 hi[M]   -> int64 0 (ack)
 *   4 mincut    : int64 want_flow, int64 W[N] -> int64 maxflow, int64 possum, uint8 side[N],
 *                 then (if want_flow) int64 flow[M]
 *   0 exit
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef int64_t i64;
typedef uint64_t u64;

static void die(const char *m) { fprintf(stderr, "fcore_engine_m3: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void *xcalloc(size_t n, size_t s) { void *p = calloc(n ? n : 1, s); if (!p) die("out of memory"); return p; }
static void rd(void *p, size_t sz, size_t n, FILE *f) { if (n && fread(p, sz, n, f) != n) die("short read"); }
static void wr(const void *p, size_t sz, size_t n, FILE *f) { if (n && fwrite(p, sz, n, f) != n) die("short write"); }
static i64 rdi(FILE *f) { i64 x; rd(&x, 8, 1, f); return x; }

#define MAXT 24
typedef struct { i64 ntips; i64 *tips; i64 nparts; uint8_t *parts; } Tile;
typedef struct { i64 nin, nT, nout; int w; uint8_t *O; } Stage;

typedef struct { u64 *key; int32_t *val; u64 cap; u64 n; } Map;
static u64 hsh(u64 k) { k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33; return k; }
static void map_init(Map *m, u64 cap) { m->cap = 1; while (m->cap < 2 * cap + 16) m->cap <<= 1; m->key = xcalloc(m->cap, 8); m->val = xmalloc(m->cap * 4); m->n = 0; }
static void map_grow(Map *m) {
    Map b; b.cap = m->cap * 2; b.key = xcalloc(b.cap, 8); b.val = xmalloc(b.cap * 4); b.n = m->n;
    for (u64 i = 0; i < m->cap; i++) if (m->key[i]) {
        u64 j = hsh(m->key[i]) & (b.cap - 1);
        while (b.key[j]) j = (j + 1) & (b.cap - 1);
        b.key[j] = m->key[i]; b.val[j] = m->val[i];
    }
    free(m->key); free(m->val); *m = b;
}
static int32_t map_get_or_add(Map *m, u64 k, int *added) {
    if (2 * (m->n + 1) > m->cap) map_grow(m);
    u64 i = hsh(k) & (m->cap - 1);
    while (m->key[i]) { if (m->key[i] == k) { *added = 0; return m->val[i]; } i = (i + 1) & (m->cap - 1); }
    m->key[i] = k; m->val[i] = (int32_t)m->n; *added = 1; return (int32_t)(m->n++);
}
static int fnd(int *par, int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; }

static inline u64 getO(const Stage *s, u64 i) {
    u64 pos = i * (u64)s->w; u64 word; memcpy(&word, s->O + (pos >> 3), 8);
    return (word >> (pos & 7)) & ((1ULL << s->w) - 1);
}
static inline void putO(Stage *s, u64 i, u64 v) {
    u64 pos = i * (u64)s->w; u64 word; memcpy(&word, s->O + (pos >> 3), 8);
    word |= v << (pos & 7); memcpy(s->O + (pos >> 3), &word, 8);
}

/* ---------------- closure max-flow (as closure_flow.c) */
static i64 PN = 0, PM = 0; static int32_t *plo, *phi;
static int32_t *to; static i64 *cap; static i64 *start; static uint32_t *adj;
static int32_t *level; static i64 *itp; static int32_t *qq; static i64 *path;
static void flow_setup(void) {
    i64 N = PN, M = PM, S = N, T = N + 1, V = N + 2, E = M + 2 * N, A2 = 2 * E;
    if (A2 >= 4294967295LL) die("too many arcs");
    to = xmalloc((size_t)A2 * 4); cap = xmalloc((size_t)A2 * 8);
    for (i64 k = 0; k < M; k++) { if (plo[k] < 0 || plo[k] >= N || phi[k] < 0 || phi[k] >= N) die("arc out of range"); to[2 * k] = phi[k]; to[2 * k + 1] = plo[k]; }
    for (i64 x = 0; x < N; x++) { i64 e = M + x; to[2 * e] = (int32_t)x; to[2 * e + 1] = (int32_t)S; e = M + N + x; to[2 * e] = (int32_t)T; to[2 * e + 1] = (int32_t)x; }
    start = xcalloc((size_t)(V + 1), 8);
    for (i64 a = 0; a < A2; a++) start[to[a ^ 1] + 1]++;
    for (i64 v = 0; v < V; v++) start[v + 1] += start[v];
    adj = xmalloc((size_t)A2 * 4);
    i64 *fill = xmalloc((size_t)V * 8); memcpy(fill, start, (size_t)V * 8);
    for (i64 a = 0; a < A2; a++) adj[fill[to[a ^ 1]]++] = (uint32_t)a;
    free(fill);
    level = xmalloc((size_t)V * 4); itp = xmalloc((size_t)V * 8); qq = xmalloc((size_t)V * 4); path = xmalloc((size_t)(V + 1) * 8);
}
static void mincut(const i64 *W, i64 *flow_out, i64 *possum_out, uint8_t *side, i64 *fl) {
    i64 N = PN, M = PM, S = N, T = N + 1, V = N + 2;
    i64 possum = 0;
    for (i64 x = 0; x < N; x++) { if (W[x] < -(INT64_MAX / 4) || W[x] > INT64_MAX / 4) die("weight range"); if (W[x] < 0) possum -= W[x]; if (possum > INT64_MAX / 4) die("weights too large"); }
    const i64 INF = possum + 1;
    for (i64 k = 0; k < M; k++) { cap[2 * k] = INF; cap[2 * k + 1] = 0; }
    for (i64 x = 0; x < N; x++) { i64 e = M + x; cap[2 * e] = W[x] < 0 ? -W[x] : 0; cap[2 * e + 1] = 0; e = M + N + x; cap[2 * e] = W[x] > 0 ? W[x] : 0; cap[2 * e + 1] = 0; }
    i64 flow = 0;
    for (;;) {
        for (i64 v = 0; v < V; v++) level[v] = -1;
        i64 qh = 0, qt = 0; level[S] = 0; qq[qt++] = (int32_t)S;
        while (qh < qt) { i64 u = qq[qh++]; for (i64 p = start[u]; p < start[u + 1]; p++) { i64 a = adj[p]; if (cap[a] > 0 && level[to[a]] < 0) { level[to[a]] = level[u] + 1; qq[qt++] = to[a]; } } }
        if (level[T] < 0) break;
        memcpy(itp, start, (size_t)V * 8);
        for (;;) {
            i64 depth = 0, u = S; int found = 0;
            for (;;) {
                if (u == T) { found = 1; break; }
                i64 p = itp[u]; const i64 end = start[u + 1]; const int32_t want = level[u] + 1;
                while (p < end) { i64 a = adj[p]; if (cap[a] > 0 && level[to[a]] == want) break; p++; }
                itp[u] = p;
                if (p < end) { path[depth++] = adj[p]; u = to[adj[p]]; }
                else { if (u == S) break; level[u] = -2; i64 a = path[--depth]; u = to[a ^ 1]; itp[u]++; }
            }
            if (!found) break;
            i64 fmin = INF;
            for (i64 i = 0; i < depth; i++) if (cap[path[i]] < fmin) fmin = cap[path[i]];
            for (i64 i = 0; i < depth; i++) { cap[path[i]] -= fmin; cap[path[i] ^ 1] += fmin; }
            flow += fmin;
        }
    }
    *flow_out = flow; *possum_out = possum;
    for (i64 x = 0; x < N; x++) side[x] = level[x] >= 0;
    if (fl) for (i64 k = 0; k < M; k++) fl[k] = INF - cap[2 * k];
}

int main(int argc, char **argv) {
    if (argc != 3) die("usage: fcore_engine_m3 spec.bin final.bin");
    FILE *f = fopen(argv[1], "rb"); if (!f) die("cannot open spec");
    i64 nt = rdi(f); if (nt < 1 || nt > 64) die("bad ntiles");
    Tile *T = xmalloc(sizeof(Tile) * nt);
    for (i64 j = 0; j < nt; j++) {
        T[j].ntips = rdi(f); if (T[j].ntips < 1 || T[j].ntips > MAXT) die("bad ntips");
        T[j].tips = xmalloc(8 * T[j].ntips); rd(T[j].tips, 8, T[j].ntips, f);
        T[j].nparts = rdi(f);
        T[j].parts = xmalloc(T[j].nparts * T[j].ntips); rd(T[j].parts, 1, T[j].nparts * T[j].ntips, f);
    }
    i64 nb = rdi(f); i64 *bnd = xmalloc(8 * nb); rd(bnd, 8, nb, f); fclose(f);

    i64 nlive = T[0].ntips, live[64]; memcpy(live, T[0].tips, 8 * nlive);
    i64 ns = T[0].nparts; uint8_t *Sst = xmalloc(ns * nlive); memcpy(Sst, T[0].parts, ns * nlive);
    Stage *st = xcalloc(nt, sizeof(Stage));
    i64 *vsize = xmalloc(8 * nt); vsize[0] = ns;
    for (i64 j = 1; j < nt; j++) {
        Tile *t = &T[j];
        int keep_prev[64], nkp = 0, keep_T[64], nkt = 0, pl[64], pt[64], np = 0;
        for (i64 i = 0; i < nlive; i++) { int in = -1; for (i64 k = 0; k < t->ntips; k++) if (t->tips[k] == live[i]) in = (int)k; if (in < 0) keep_prev[nkp++] = (int)i; else { pl[np] = (int)i; pt[np] = in; np++; } }
        for (i64 k = 0; k < t->ntips; k++) { int in = 0; for (i64 i = 0; i < nlive; i++) if (live[i] == t->tips[k]) in = 1; if (!in) keep_T[nkt++] = (int)k; }
        i64 nnew = nkp + nkt; if (nnew > 16) die("more than 16 live tips");
        i64 newlive[64];
        for (int a = 0; a < nkp; a++) newlive[a] = live[keep_prev[a]];
        for (int a = 0; a < nkt; a++) newlive[nkp + a] = t->tips[keep_T[a]];
        i64 nT = t->nparts; st[j].nin = ns; st[j].nT = nT;
        Map m; map_init(&m, 1 << 16);
        i64 capn = 1 << 16, nout = 0; uint8_t *NS = xmalloc(capn * nnew);
        for (int pass = 0; pass < 2; pass++) {
            if (pass == 1) {
                int w = 1; while ((1LL << w) < nout) w++;
                st[j].w = w;
                u64 bytes = ((u64)ns * (u64)nT * (u64)w + 7) / 8 + 16;
                st[j].O = xcalloc(bytes, 1);
            }
            for (i64 si = 0; si < ns; si++) {
                const uint8_t *sg = Sst + si * nlive; int ks = 0;
                for (i64 i = 0; i < nlive; i++) if (sg[i] + 1 > ks) ks = sg[i] + 1;
                for (i64 ti = 0; ti < nT; ti++) {
                    const uint8_t *tau = t->parts + ti * t->ntips;
                    int par[2 * MAXT + 32];
                    for (int a = 0; a < ks + t->ntips; a++) par[a] = a;
                    for (int q = 0; q < np; q++) { int ra = fnd(par, sg[pl[q]]), rb = fnd(par, ks + tau[pt[q]]); if (ra != rb) par[rb] = ra; }
                    int mp[2 * MAXT + 32]; for (int a = 0; a < ks + t->ntips; a++) mp[a] = -1;
                    int nl = 0; uint8_t lab[64];
                    for (int a = 0; a < nkp; a++) { int r = fnd(par, sg[keep_prev[a]]); if (mp[r] < 0) mp[r] = nl++; lab[a] = (uint8_t)mp[r]; }
                    for (int a = 0; a < nkt; a++) { int r = fnd(par, ks + tau[keep_T[a]]); if (mp[r] < 0) mp[r] = nl++; lab[nkp + a] = (uint8_t)mp[r]; }
                    u64 key = 0; for (int a = 0; a < nnew; a++) key |= (u64)lab[a] << (4 * a);
                    key += 1;
                    int added; int32_t o = map_get_or_add(&m, key, &added);
                    if (pass == 0) {
                        if (added) { if (nout == capn) { capn *= 2; NS = realloc(NS, capn * nnew); if (!NS) die("oom NS"); } memcpy(NS + nout * nnew, lab, nnew); nout++; }
                    } else {
                        if (added) die("pass 2 found a new state");
                        putO(&st[j], (u64)si * nT + ti, (u64)o);
                    }
                }
            }
        }
        free(m.key); free(m.val);
        st[j].nout = nout; vsize[j] = nout;
        fprintf(stderr, "fcore_engine_m3: stage %lld: %lld states x %lld parts -> %lld states, %lld live tips, %d bits\n",
                (long long)j, (long long)ns, (long long)nT, (long long)nout, (long long)nnew, st[j].w);
        free(Sst); Sst = NS; ns = nout; nlive = nnew; memcpy(live, newlive, 8 * nnew);
    }
    if (nlive != nb) die("live tips at the end != boundary size");
    for (i64 i = 0; i < nb; i++) { int ok = 0; for (i64 k = 0; k < nlive; k++) if (live[k] == bnd[i]) ok = 1; if (!ok) die("live != boundary"); }
    FILE *g = fopen(argv[2], "wb"); if (!g) die("cannot write final");
    wr(&nlive, 8, 1, g); wr(live, 8, nlive, g); wr(&ns, 8, 1, g); wr(Sst, 1, ns * nlive, g); fclose(g);
    free(Sst);
    fprintf(stderr, "fcore_engine_m3: built, %lld final states\n", (long long)ns); fflush(stderr);

    double **V = xmalloc(sizeof(double *) * nt); double **tf = xmalloc(sizeof(double *) * nt);
    double **gb = xmalloc(sizeof(double *) * nt); double **tb = xmalloc(sizeof(double *) * nt);
    u64 **tm = xmalloc(sizeof(u64 *) * nt);
    i64 maxv = 0;
    for (i64 j = 0; j < nt; j++) {
        V[j] = xmalloc(8 * vsize[j]); gb[j] = xmalloc(8 * vsize[j]);
        tf[j] = xmalloc(8 * T[j].nparts); tb[j] = xmalloc(8 * T[j].nparts); tm[j] = xmalloc(8 * T[j].nparts);
        if (vsize[j] > maxv) maxv = vsize[j];
    }
    u64 *ma = xmalloc(8 * maxv), *mb = xmalloc(8 * maxv);
    i64 *Wb = NULL; uint8_t *side = NULL; i64 *flb = NULL;
    for (;;) {
        i64 cmd; if (fread(&cmd, 8, 1, stdin) != 1) break;
        if (cmd == 0) break;
        if (cmd == 1) {
            for (i64 j = 0; j < nt; j++) rd(tf[j], 8, T[j].nparts, stdin);
            memcpy(V[0], tf[0], 8 * T[0].nparts);
            for (i64 j = 1; j < nt; j++) {
                i64 nin = st[j].nin, nT = st[j].nT; double *vb = V[j]; const double *va = V[j - 1], *tv = tf[j];
                memset(vb, 0, 8 * st[j].nout);
                for (i64 s = 0; s < nin; s++) { double x = va[s]; if (x == 0.0) continue; u64 base = (u64)s * nT; for (i64 t = 0; t < nT; t++) vb[getO(&st[j], base + t)] += x * tv[t]; }
            }
            wr(V[nt - 1], 8, ns, stdout); fflush(stdout);
        } else if (cmd == 3) {
            rd(gb[nt - 1], 8, ns, stdin);
            for (i64 j = nt - 1; j >= 1; j--) {
                i64 nin = st[j].nin, nT = st[j].nT; const double *gj = gb[j], *va = V[j - 1], *tv = tf[j];
                double *gp = gb[j - 1], *tbj = tb[j];
                memset(tbj, 0, 8 * nT);
                for (i64 s = 0; s < nin; s++) {
                    u64 base = (u64)s * nT; double acc = 0.0, x = va[s];
                    for (i64 t = 0; t < nT; t++) { double gv = gj[getO(&st[j], base + t)]; acc += tv[t] * gv; tbj[t] += x * gv; }
                    gp[s] = acc;
                }
            }
            memcpy(tb[0], gb[0], 8 * T[0].nparts);
            for (i64 j = 0; j < nt; j++) wr(tb[j], 8, T[j].nparts, stdout);
            fflush(stdout);
        } else if (cmd == 2) {
            u64 q; rd(&q, 8, 1, stdin); if (q < 3 || q >> 63) die("bad modulus");
            for (i64 j = 0; j < nt; j++) rd(tm[j], 8, T[j].nparts, stdin);
            memcpy(ma, tm[0], 8 * T[0].nparts);
            for (i64 j = 1; j < nt; j++) {
                i64 nin = st[j].nin, nT = st[j].nT; const u64 *tv = tm[j];
                memset(mb, 0, 8 * st[j].nout);
                for (i64 s = 0; s < nin; s++) { u64 x = ma[s]; if (!x) continue; u64 base = (u64)s * nT;
                    for (i64 t = 0; t < nT; t++) { u64 r = (u64)(((unsigned __int128)x * tv[t]) % q); u64 o = getO(&st[j], base + t); u64 y = mb[o] + r; mb[o] = y >= q ? y - q : y; } }
                u64 *tmp = ma; ma = mb; mb = tmp;
            }
            wr(ma, 8, ns, stdout); fflush(stdout);
        } else if (cmd == 5) {
            PN = rdi(stdin); PM = rdi(stdin);
            plo = xmalloc(4 * PM); phi = xmalloc(4 * PM); rd(plo, 4, PM, stdin); rd(phi, 4, PM, stdin);
            flow_setup();
            Wb = xmalloc(8 * PN); side = xmalloc(PN); flb = xmalloc(8 * (PM ? PM : 1));
            i64 ack = 0; wr(&ack, 8, 1, stdout); fflush(stdout);
        } else if (cmd == 4) {
            if (!PN) die("poset not set");
            i64 want = rdi(stdin); rd(Wb, 8, PN, stdin);
            i64 fl, ps; mincut(Wb, &fl, &ps, side, want ? flb : NULL);
            wr(&fl, 8, 1, stdout); wr(&ps, 8, 1, stdout); wr(side, 1, PN, stdout);
            if (want) wr(flb, 8, PM, stdout);
            fflush(stdout);
        } else die("bad command");
    }
    return 0;
}
