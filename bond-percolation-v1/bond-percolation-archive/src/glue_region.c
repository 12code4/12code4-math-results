/* glue_region.c -- tile-level gluing DP (same algorithm and state numbering as
 * kagome_regions.glue) plus a propagation server, for regions too large for the Python DP
 * ((4,6,12) region F: 6 units, up to 14 live tips, ~3e8 joins in the last stage).
 *
 * Usage:  glue_region spec.bin final.bin
 *   spec.bin : int64 ntiles; for each tile: int64 ntips, int64 tip ids[ntips], int64 nparts,
 *              uint8 parts[nparts][ntips] (RGS labels over the tile's tips);
 *              int64 nbnd, int64 boundary ids[nbnd]   (only used to check the final live set)
 *   final.bin: written after the build: int64 nlive, int64 live ids[nlive], int64 nfinal,
 *              uint8 states[nfinal][nlive]  (RGS over the final live order; the caller permutes
 *              to the boundary order and canonicalises, exactly as kagome_regions.glue does)
 * Then the program serves requests on stdin/stdout (binary, native endianness):
 *   int64 cmd = 1 (float): for each tile j, double t_j[nparts_j]  ->  double out[nfinal]
 *   int64 cmd = 2 (mod p): uint64 q (prime < 2^63); for each tile, uint64 t_j[nparts_j] (residues)
 *                          ->  uint64 out[nfinal]  (the region law numerators mod q)
 *   int64 cmd = 0: exit.
 * The law is  v_1 = t_1;  v_{j+1}[O_j[s*nT + t]] += v_j[s] * t_{j+1}[t]  (all pairs (s,t)),
 * i.e. the stage arrays A, T of the Python DP are implicit (A = idx / nT, T = idx % nT).
 * Soundness does not depend on this file: the caller checks the realised partitions against
 * NC(n), the exact laws sum to 1, and (in --validate) equality with the Python DP.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

typedef int64_t i64;
typedef uint64_t u64;

static void die(const char *m) { fprintf(stderr, "glue_region: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void rd(void *p, size_t sz, size_t n, FILE *f) { if (fread(p, sz, n, f) != n) die("short read"); }
static void wr(const void *p, size_t sz, size_t n, FILE *f) { if (fwrite(p, sz, n, f) != n) die("short write"); }
static i64 rdi(FILE *f) { i64 x; rd(&x, 8, 1, f); return x; }

#define MAXT 24

typedef struct { i64 ntips; i64 *tips; i64 nparts; uint8_t *parts; } Tile;
typedef struct { i64 nin, nT, nout; int32_t *O; } Stage;

/* ---- hash map u64 key (packed RGS, 4 bits per tip, +1 so 0 = empty) -> index */
typedef struct { u64 *key; int32_t *val; u64 cap; u64 n; } Map;
static void map_init(Map *m, u64 cap) {
    m->cap = 1; while (m->cap < 2 * cap + 16) m->cap <<= 1;
    m->key = calloc(m->cap, 8); m->val = xmalloc(m->cap * 4); m->n = 0;
    if (!m->key) die("out of memory (map)");
}
static u64 hsh(u64 k) { k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33; return k; }
static void map_grow(Map *m);
static int32_t map_get_or_add(Map *m, u64 k, int *added) {
    if (2 * (m->n + 1) > m->cap) map_grow(m);
    u64 i = hsh(k) & (m->cap - 1);
    while (m->key[i]) {
        if (m->key[i] == k) { *added = 0; return m->val[i]; }
        i = (i + 1) & (m->cap - 1);
    }
    m->key[i] = k; m->val[i] = (int32_t)m->n; *added = 1;
    return (int32_t)(m->n++);
}
static void map_grow(Map *m) {
    Map b; b.cap = m->cap * 2; b.key = calloc(b.cap, 8); b.val = xmalloc(b.cap * 4); b.n = m->n;
    if (!b.key) die("out of memory (map grow)");
    for (u64 i = 0; i < m->cap; i++) if (m->key[i]) {
        u64 j = hsh(m->key[i]) & (b.cap - 1);
        while (b.key[j]) j = (j + 1) & (b.cap - 1);
        b.key[j] = m->key[i]; b.val[j] = m->val[i];
    }
    free(m->key); free(m->val); *m = b;
}

static int fnd(int *par, int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; }

int main(int argc, char **argv) {
    if (argc != 3) die("usage: glue_region spec.bin final.bin");
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    FILE *f = fopen(argv[1], "rb");
    if (!f) die("cannot open spec");
    i64 nt = rdi(f);
    if (nt < 1 || nt > 64) die("bad ntiles");
    Tile *T = xmalloc(sizeof(Tile) * nt);
    for (i64 j = 0; j < nt; j++) {
        T[j].ntips = rdi(f);
        if (T[j].ntips < 1 || T[j].ntips > MAXT) die("bad ntips");
        T[j].tips = xmalloc(8 * T[j].ntips); rd(T[j].tips, 8, T[j].ntips, f);
        T[j].nparts = rdi(f);
        T[j].parts = xmalloc(T[j].nparts * T[j].ntips); rd(T[j].parts, 1, T[j].nparts * T[j].ntips, f);
    }
    i64 nb = rdi(f);
    i64 *bnd = xmalloc(8 * nb); rd(bnd, 8, nb, f);
    fclose(f);

    /* states: packed rows of `nlive` uint8 labels */
    i64 nlive = T[0].ntips;
    i64 live[64];
    memcpy(live, T[0].tips, 8 * nlive);
    i64 ns = T[0].nparts;
    uint8_t *S = xmalloc(ns * nlive);
    memcpy(S, T[0].parts, ns * nlive);
    Stage *st = xmalloc(sizeof(Stage) * nt);
    for (i64 j = 1; j < nt; j++) {
        Tile *t = &T[j];
        int keep_prev[64], nkp = 0, keep_T[64], nkt = 0, pl[64], pt[64], np = 0;
        for (i64 i = 0; i < nlive; i++) {
            int in = -1;
            for (i64 k = 0; k < t->ntips; k++) if (t->tips[k] == live[i]) in = (int)k;
            if (in < 0) keep_prev[nkp++] = (int)i; else { pl[np] = (int)i; pt[np] = in; np++; }
        }
        for (i64 k = 0; k < t->ntips; k++) {
            int in = 0;
            for (i64 i = 0; i < nlive; i++) if (live[i] == t->tips[k]) in = 1;
            if (!in) keep_T[nkt++] = (int)k;
        }
        i64 nnew = nkp + nkt;
        if (nnew > 16) die("more than 16 live tips");
        i64 newlive[64];
        for (int a = 0; a < nkp; a++) newlive[a] = live[keep_prev[a]];
        for (int a = 0; a < nkt; a++) newlive[nkp + a] = t->tips[keep_T[a]];
        i64 nT = t->nparts;
        st[j].nin = ns; st[j].nT = nT;
        st[j].O = xmalloc(sizeof(int32_t) * (size_t)ns * (size_t)nT);
        Map m; map_init(&m, 1 << 16);
        i64 cap = 1 << 16, nout = 0;
        uint8_t *NS = xmalloc(cap * nnew);
        for (i64 si = 0; si < ns; si++) {
            const uint8_t *sg = S + si * nlive;
            int ks = 0;
            for (i64 i = 0; i < nlive; i++) if (sg[i] + 1 > ks) ks = sg[i] + 1;
            for (i64 ti = 0; ti < nT; ti++) {
                const uint8_t *tau = t->parts + ti * t->ntips;
                int par[2 * MAXT + 32];
                for (int a = 0; a < ks + t->ntips; a++) par[a] = a;
                for (int q = 0; q < np; q++) {
                    int ra = fnd(par, sg[pl[q]]), rb = fnd(par, ks + tau[pt[q]]);
                    if (ra != rb) par[rb] = ra;
                }
                int mp[2 * MAXT + 32];
                for (int a = 0; a < ks + t->ntips; a++) mp[a] = -1;
                int nl = 0;
                uint8_t lab[64];
                for (int a = 0; a < nkp; a++) {
                    int r = fnd(par, sg[keep_prev[a]]);
                    if (mp[r] < 0) mp[r] = nl++;
                    lab[a] = (uint8_t)mp[r];
                }
                for (int a = 0; a < nkt; a++) {
                    int r = fnd(par, ks + tau[keep_T[a]]);
                    if (mp[r] < 0) mp[r] = nl++;
                    lab[nkp + a] = (uint8_t)mp[r];
                }
                u64 key = 0;
                for (int a = 0; a < nnew; a++) key |= (u64)lab[a] << (4 * a);
                key += 1;  /* never 0 */
                int added;
                int32_t o = map_get_or_add(&m, key, &added);
                if (added) {
                    if (nout == cap) { cap *= 2; NS = realloc(NS, cap * nnew); if (!NS) die("oom NS"); }
                    memcpy(NS + nout * nnew, lab, nnew);
                    nout++;
                }
                st[j].O[si * nT + ti] = o;
            }
        }
        free(m.key); free(m.val);
        st[j].nout = nout;
        fprintf(stderr, "glue_region: stage %lld: %lld states x %lld parts -> %lld states, %lld live tips\n",
                (long long)j, (long long)ns, (long long)nT, (long long)nout, (long long)nnew);
        free(S);
        S = NS; ns = nout; nlive = nnew;
        memcpy(live, newlive, 8 * nnew);
    }
    if (nlive != nb) die("live tips at the end != boundary size");
    for (i64 i = 0; i < nb; i++) {
        int ok = 0;
        for (i64 k = 0; k < nlive; k++) if (live[k] == bnd[i]) ok = 1;
        if (!ok) die("live tips at the end != boundary");
    }
    FILE *g = fopen(argv[2], "wb");
    if (!g) die("cannot write final");
    wr(&nlive, 8, 1, g); wr(live, 8, nlive, g); wr(&ns, 8, 1, g); wr(S, 1, ns * nlive, g);
    fclose(g);
    fprintf(stderr, "glue_region: built, %lld final states\n", (long long)ns);
    fflush(stderr);

    /* ---- server */
    i64 maxn = 0;
    for (i64 j = 0; j < nt; j++) { if (T[j].nparts > maxn) maxn = T[j].nparts; if (j && st[j].nout > maxn) maxn = st[j].nout; }
    double **tf = xmalloc(sizeof(double *) * nt);
    u64 **tm = xmalloc(sizeof(u64 *) * nt);
    for (i64 j = 0; j < nt; j++) { tf[j] = xmalloc(8 * T[j].nparts); tm[j] = xmalloc(8 * T[j].nparts); }
    double *va = xmalloc(8 * maxn), *vb = xmalloc(8 * maxn);
    u64 *ma = xmalloc(8 * maxn), *mb = xmalloc(8 * maxn);
    for (;;) {
        i64 cmd;
        if (fread(&cmd, 8, 1, stdin) != 1) break;
        if (cmd == 0) break;
        if (cmd == 1) {
            for (i64 j = 0; j < nt; j++) rd(tf[j], 8, T[j].nparts, stdin);
            memcpy(va, tf[0], 8 * T[0].nparts);
            for (i64 j = 1; j < nt; j++) {
                i64 nin = st[j].nin, nT = st[j].nT;
                memset(vb, 0, 8 * st[j].nout);
                const int32_t *O = st[j].O;
                const double *tv = tf[j];
                for (i64 s = 0; s < nin; s++) {
                    double x = va[s];
                    if (x == 0.0) continue;
                    const int32_t *Os = O + s * nT;
                    for (i64 t = 0; t < nT; t++) vb[Os[t]] += x * tv[t];
                }
                double *tmp = va; va = vb; vb = tmp;
            }
            wr(va, 8, ns, stdout);
            fflush(stdout);
        } else if (cmd == 2) {
            u64 q;
            rd(&q, 8, 1, stdin);
            if (q < 3 || q >> 63) die("bad modulus");
            for (i64 j = 0; j < nt; j++) rd(tm[j], 8, T[j].nparts, stdin);
            memcpy(ma, tm[0], 8 * T[0].nparts);
            for (i64 j = 1; j < nt; j++) {
                i64 nin = st[j].nin, nT = st[j].nT;
                memset(mb, 0, 8 * st[j].nout);
                const int32_t *O = st[j].O;
                const u64 *tv = tm[j];
                for (i64 s = 0; s < nin; s++) {
                    u64 x = ma[s];
                    if (!x) continue;
                    const int32_t *Os = O + s * nT;
                    for (i64 t = 0; t < nT; t++) {
                        u64 r = (u64)(((unsigned __int128)x * tv[t]) % q);
                        u64 y = mb[Os[t]] + r;
                        mb[Os[t]] = y >= q ? y - q : y;
                    }
                }
                u64 *tmp = ma; ma = mb; mb = tmp;
            }
            wr(ma, 8, ns, stdout);
            fflush(stdout);
        } else die("bad command");
    }
    return 0;
}
