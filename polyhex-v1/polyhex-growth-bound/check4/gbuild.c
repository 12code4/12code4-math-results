/* check4/gbuild.c -- independent C builder for the DFS window grammar
 * (paper/main.tex, Definition "States and the grammar G"), written from the
 * mathematical description only.
 *
 * usage: gbuild CONFIG OUTDIR
 * CONFIG (text):
 *   order a0 .. a5        offsets relative to the incoming direction (node frame d_0)
 *   root_order b0 .. b5   absolute order at the root
 *   exit union|none       exit restriction (see grammar.py)
 *   cells n a1 b1 ... an bn   window, axial cells in the node frame (parent at d_3)
 * OUTDIR receives raw little-endian arrays (see write_out) and meta.txt.
 *
 * Closure = least fixed point of (reachable types, realizable exits), computed
 * in rounds.  Then the chain DAG: node = (type, level i, Sigma); level-0 node
 * of type t has Sigma_0 = S u F(t); from (i, Sigma) a skip edge (weight 1) to
 * (i+1, Sigma) and, for every exit o of the child type
 * t' = (nonroot, T_k(Sigma)) with k = F(t)[i], a take edge (weight Y_{t',o}) to
 * (i+1, Sigma u U_k(o)).  End nodes (level |F(t)|) feed Y_{t, exit(Sigma)}.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/stat.h>

typedef uint64_t u64;
static int DX[6] = {1, 1, 0, -1, -1, 0}, DY[6] = {0, -1, -1, 0, 1, 1};

static void rot1(int *a, int *b) { int na = *a + *b, nb = -*a; *a = na; *b = nb; }
static void rotk(int *a, int *b, int k) { k = ((k % 6) + 6) % 6; while (k--) rot1(a, b); }

static int nW, Wa[64], Wb[64];
static int order[6], rorder[6], exit_none = 0;
static u64 dbit[6], Xmask;
static u64 Ttab[6][8][256], Utab[6][8][256];

static int cell_index(int a, int b) {
    for (int i = 0; i < nW; i++) if (Wa[i] == a && Wb[i] == b) return i;
    return -1;
}
static inline u64 apply(u64 tab[8][256], u64 m) {
    u64 r = 0;
    for (int c = 0; c < 8 && m; c++, m >>= 8) r |= tab[c][m & 255];
    return r;
}
static void build_tables(void) {
    int tmap[6][64], umap[6][64];
    for (int k = 0; k < 6; k++)
        for (int i = 0; i < nW; i++) {
            int a = Wa[i] - DX[k], b = Wb[i] - DY[k];
            rotk(&a, &b, -k);
            tmap[k][i] = cell_index(a, b);
            a = Wa[i]; b = Wb[i]; rotk(&a, &b, k); a += DX[k]; b += DY[k];
            umap[k][i] = cell_index(a, b);
        }
    for (int k = 0; k < 6; k++)
        for (int c = 0; c < 8; c++)
            for (int v = 0; v < 256; v++) {
                u64 rt = 0, ru = 0;
                for (int j = 0; j < 8; j++)
                    if (v >> j & 1) {
                        int i = 8 * c + j;
                        if (i >= nW) continue;
                        if (tmap[k][i] >= 0) rt |= 1ULL << tmap[k][i];
                        if (umap[k][i] >= 0) ru |= 1ULL << umap[k][i];
                    }
                Ttab[k][c][v] = rt; Utab[k][c][v] = ru;
            }
    for (int k = 0; k < 6; k++) {
        int i = cell_index(DX[k], DY[k]);
        if (i < 0) { fprintf(stderr, "window must contain N(0)\n"); exit(1); }
        dbit[k] = 1ULL << i;
    }
    Xmask = 0;
    if (exit_none) { Xmask = nW == 64 ? ~0ULL : (1ULL << nW) - 1; }
    else
        for (int k = 0; k < 6; k++)
            for (int i = 0; i < nW; i++) {
                int a = Wa[i], b = Wb[i]; rotk(&a, &b, k); a -= 1;  /* d_3 + rho^k W */
                int j = cell_index(a, b);
                if (j >= 0) Xmask |= 1ULL << j;
            }
}

/* ---------- hash map u64 -> int32 (open addressing, generation-stamped so
 * that clearing is O(1)) ---------- */
typedef struct { u64 *key; int32_t *val; uint32_t *gen; uint32_t cur; size_t cap, n; } hmap;
static inline u64 mix(u64 x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
static void hm_init(hmap *h, size_t cap) {
    h->cap = cap; h->n = 0; h->cur = 1;
    h->key = malloc(cap * sizeof(u64)); h->val = malloc(cap * sizeof(int32_t));
    h->gen = calloc(cap, sizeof(uint32_t));
}
static void hm_clear(hmap *h) {
    h->n = 0;
    if (++h->cur == 0) { memset(h->gen, 0, h->cap * sizeof(uint32_t)); h->cur = 1; }
}
static void hm_grow(hmap *h);
static inline int32_t *hm_slot(hmap *h, u64 k, int *isnew) {
    if (2 * (h->n + 1) > h->cap) hm_grow(h);
    size_t i = mix(k) & (h->cap - 1);
    while (h->gen[i] == h->cur) {
        if (h->key[i] == k) { *isnew = 0; return &h->val[i]; }
        i = (i + 1) & (h->cap - 1);
    }
    h->gen[i] = h->cur; h->key[i] = k; h->val[i] = -1; h->n++; *isnew = 1; return &h->val[i];
}
static inline int32_t hm_get(const hmap *h, u64 k) {
    size_t i = mix(k) & (h->cap - 1);
    while (h->gen[i] == h->cur) {
        if (h->key[i] == k) return h->val[i];
        i = (i + 1) & (h->cap - 1);
    }
    return -1;
}
static void hm_grow(hmap *h) {
    hmap n2; hm_init(&n2, h->cap * 2);
    for (size_t i = 0; i < h->cap; i++)
        if (h->gen[i] == h->cur) { int nw; *hm_slot(&n2, h->key[i], &nw) = h->val[i]; }
    free(h->key); free(h->val); free(h->gen); *h = n2;
}

/* exact (type, exit) pair set */
typedef struct { u64 *ko; int32_t *kt; uint8_t *used; size_t cap, n; } pset;
static void ps_init(pset *p, size_t cap) { p->cap = cap; p->n = 0; p->ko = malloc(cap * 8); p->kt = malloc(cap * 4); p->used = calloc(cap, 1); }
static int ps_add(pset *p, int t, u64 o);
static void ps_grow(pset *p) {
    pset q; ps_init(&q, p->cap * 2);
    for (size_t i = 0; i < p->cap; i++) if (p->used[i]) ps_add(&q, p->kt[i], p->ko[i]);
    free(p->ko); free(p->kt); free(p->used); *p = q;
}
static int ps_add(pset *p, int t, u64 o) {   /* 1 if new */
    if (2 * (p->n + 1) > p->cap) ps_grow(p);
    size_t i = (mix(o) ^ mix((u64)t * 0x9e3779b97f4a7c15ULL + 1)) & (p->cap - 1);
    while (p->used[i]) {
        if (p->ko[i] == o && p->kt[i] == t) return 0;
        i = (i + 1) & (p->cap - 1);
    }
    p->used[i] = 1; p->ko[i] = o; p->kt[i] = t; p->n++; return 1;
}

/* ---------- types and exits ---------- */
static int ntypes = 0, captypes = 0;
static u64 *tmask; static uint8_t *troot;
static u64 **texits; static int *tnex, *tcapex;
static hmap typemap;          /* nonroot types: mask -> id */
static pset pairset;          /* realized (type, exit) pairs */
static int nvars = 0; static int32_t *vtype; static u64 *vexit;

static int add_type(int isroot, u64 m) {
    if (ntypes == captypes) {
        captypes = captypes ? 2 * captypes : 1024;
        tmask = realloc(tmask, captypes * sizeof(u64)); troot = realloc(troot, captypes);
        texits = realloc(texits, captypes * sizeof(u64 *));
        tnex = realloc(tnex, captypes * sizeof(int)); tcapex = realloc(tcapex, captypes * sizeof(int));
    }
    tmask[ntypes] = m; troot[ntypes] = isroot; texits[ntypes] = NULL; tnex[ntypes] = tcapex[ntypes] = 0;
    return ntypes++;
}
static int get_type(u64 m, int *created) {
    int isnew; int32_t *s = hm_slot(&typemap, m, &isnew);
    if (isnew) { *s = add_type(0, m); *created = 1; }
    return *s;
}
static int add_exit(int t, u64 o) {
    if (!ps_add(&pairset, t, o)) return 0;
    if (tnex[t] == tcapex[t]) { tcapex[t] = tcapex[t] ? 2 * tcapex[t] : 4; texits[t] = realloc(texits[t], tcapex[t] * sizeof(u64)); }
    texits[t][tnex[t]++] = o;
    return 1;
}

static int free_list(int t, int *F) {
    int m = 0; const int *ord = troot[t] ? rorder : order;
    for (int i = 0; i < 6; i++) if (!(tmask[t] & dbit[ord[i]])) F[m++] = ord[i];
    return m;
}

/* level sets for the chain enumeration */
static u64 *lvl[7]; static int nlvl[7], caplvl[7];
static hmap lvset;
static void lvl_push(int L, u64 s) {
    if (nlvl[L] == caplvl[L]) { caplvl[L] = caplvl[L] ? 2 * caplvl[L] : 1024; lvl[L] = realloc(lvl[L], caplvl[L] * sizeof(u64)); }
    lvl[L][nlvl[L]++] = s;
}

static long closure(void) {
    long round = 0;
    for (;;) {
        round++;
        int changed = 0;
        for (int t = 0; t < ntypes; t++) {
            int F[6], m = free_list(t, F);
            u64 s0 = tmask[t];
            for (int i = 0; i < m; i++) s0 |= dbit[F[i]];
            nlvl[0] = 0; lvl_push(0, s0);
            for (int i = 0; i < m; i++) {
                int k = F[i];
                hm_clear(&lvset); nlvl[i + 1] = 0;
                for (int a = 0; a < nlvl[i]; a++) {
                    u64 sg = lvl[i][a]; int nw;
                    hm_slot(&lvset, sg, &nw); if (nw) lvl_push(i + 1, sg);
                    int cr = 0, ct = get_type(apply(Ttab[k], sg), &cr);
                    if (cr) changed = 1;
                    for (int e = 0; e < tnex[ct]; e++) {
                        u64 s2 = sg | apply(Utab[k], texits[ct][e]);
                        hm_slot(&lvset, s2, &nw); if (nw) lvl_push(i + 1, s2);
                    }
                }
            }
            for (int a = 0; a < nlvl[m]; a++) {
                u64 o = troot[t] ? 0 : (lvl[m][a] & Xmask);
                if (add_exit(t, o)) changed = 1;
            }
        }
        long ne = 0; for (int t = 0; t < ntypes; t++) ne += tnex[t];
        fprintf(stderr, "round %ld: %d types, %ld exits\n", round, ntypes, ne);
        if (!changed) break;
    }
    return round;
}

/* ---------- variables and DAG ---------- */
static int *vbase;
static int var_of(int t, u64 o) {
    /* exits of t are sorted after closure: binary search */
    int lo = 0, hi = tnex[t] - 1;
    while (lo <= hi) { int mid = (lo + hi) / 2; if (texits[t][mid] == o) return vbase[t] + mid; if (texits[t][mid] < o) lo = mid + 1; else hi = mid - 1; }
    fprintf(stderr, "missing variable\n"); exit(2);
}
static int cmpu64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }

typedef struct { int32_t *a; size_t n, cap; } ivec;
static void iv_push(ivec *v, int32_t x) { if (v->n == v->cap) { v->cap = v->cap ? 2 * v->cap : 1 << 16; v->a = realloc(v->a, v->cap * sizeof(int32_t)); } v->a[v->n++] = x; }

static ivec esrc[6], edst[6], evar[6], endn, endv;
static uint8_t *nlevel; static size_t nnodes = 0, capnodes = 0;
static int new_node(int L) {
    if (nnodes == capnodes) { capnodes = capnodes ? 2 * capnodes : 1 << 20; nlevel = realloc(nlevel, capnodes); }
    nlevel[nnodes] = L; return (int)nnodes++;
}

static void build_dag(void) {
    hmap lv[7]; for (int i = 0; i < 7; i++) hm_init(&lv[i], 1024);
    for (int t = 0; t < ntypes; t++) {
        int F[6], m = free_list(t, F);
        u64 s0 = tmask[t];
        for (int i = 0; i < m; i++) s0 |= dbit[F[i]];
        nlvl[0] = 0; lvl_push(0, s0);
        hm_clear(&lv[0]); int nw; *hm_slot(&lv[0], s0, &nw) = new_node(0);
        for (int i = 0; i < m; i++) {
            int k = F[i];
            hm_clear(&lv[i + 1]); nlvl[i + 1] = 0;
            for (int a = 0; a < nlvl[i]; a++) {
                u64 sg = lvl[i][a]; int src = hm_get(&lv[i], sg);
                int32_t *d = hm_slot(&lv[i + 1], sg, &nw);
                if (nw) { *d = new_node(i + 1); lvl_push(i + 1, sg); }
                iv_push(&esrc[i], src); iv_push(&edst[i], *d); iv_push(&evar[i], -1);
                int ct = hm_get(&typemap, apply(Ttab[k], sg));
                if (ct < 0) { fprintf(stderr, "child type missing\n"); exit(2); }
                for (int e = 0; e < tnex[ct]; e++) {
                    u64 s2 = sg | apply(Utab[k], texits[ct][e]);
                    d = hm_slot(&lv[i + 1], s2, &nw);
                    if (nw) { *d = new_node(i + 1); lvl_push(i + 1, s2); }
                    iv_push(&esrc[i], src); iv_push(&edst[i], *d); iv_push(&evar[i], vbase[ct] + e);
                }
            }
        }
        for (int a = 0; a < nlvl[m]; a++) {
            u64 o = troot[t] ? 0 : (lvl[m][a] & Xmask);
            iv_push(&endn, hm_get(&lv[m], lvl[m][a])); iv_push(&endv, var_of(t, o));
        }
    }
}

static void wr(const char *dir, const char *name, const void *p, size_t sz, size_t n) {
    char path[4096]; snprintf(path, sizeof path, "%s/%s", dir, name);
    FILE *f = fopen(path, "wb"); if (!f) { perror(path); exit(1); }
    if (n && fwrite(p, sz, n, f) != n) { perror("write"); exit(1); }
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: gbuild CONFIG OUTDIR\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); if (!f) { perror(argv[1]); return 1; }
    char key[64];
    while (fscanf(f, "%63s", key) == 1) {
        if (!strcmp(key, "order")) for (int i = 0; i < 6; i++) { if (fscanf(f, "%d", &order[i]) != 1) return 1; order[i] = ((order[i] % 6) + 6) % 6; }
        else if (!strcmp(key, "root_order")) for (int i = 0; i < 6; i++) { if (fscanf(f, "%d", &rorder[i]) != 1) return 1; rorder[i] = ((rorder[i] % 6) + 6) % 6; }
        else if (!strcmp(key, "exit")) { char m[32]; if (fscanf(f, "%31s", m) != 1) return 1; exit_none = !strcmp(m, "none"); }
        else if (!strcmp(key, "cells")) { if (fscanf(f, "%d", &nW) != 1 || nW > 64) return 1; for (int i = 0; i < nW; i++) if (fscanf(f, "%d %d", &Wa[i], &Wb[i]) != 2) return 1; }
        else { fprintf(stderr, "bad key %s\n", key); return 1; }
    }
    fclose(f);
    for (int i = 0; i < 6; i++) for (int j = 0; j < i; j++)
        if (order[i] == order[j] || rorder[i] == rorder[j]) { fprintf(stderr, "order not a permutation\n"); return 1; }
    build_tables();
    hm_init(&typemap, 1 << 16); ps_init(&pairset, 1 << 16); hm_init(&lvset, 1 << 12);
    int oi = cell_index(0, 0);
    add_type(1, oi >= 0 ? 1ULL << oi : 0);   /* root type, id 0 */
    long rounds = closure();
    vbase = malloc(ntypes * sizeof(int));
    for (int t = 0; t < ntypes; t++) { qsort(texits[t], tnex[t], sizeof(u64), cmpu64); vbase[t] = nvars; nvars += tnex[t]; }
    fprintf(stderr, "closure: %d types, %d variables, %ld rounds\n", ntypes, nvars, rounds);
    build_dag();
    size_t ne = 0; for (int i = 0; i < 6; i++) ne += esrc[i].n;
    size_t nmono = 0;
    { /* monomial count = number of paths, in 128-bit-safe double-check */
        double *cnt = calloc(nnodes, sizeof *cnt), tot = 0;
        for (size_t i = 0; i < nnodes; i++) if (nlevel[i] == 0) cnt[i] = 1;
        for (int L = 0; L < 6; L++) for (size_t e = 0; e < esrc[L].n; e++) cnt[edst[L].a[e]] += cnt[esrc[L].a[e]];
        for (size_t e = 0; e < endn.n; e++) tot += cnt[endn.a[e]];
        if (tot > 9e15) { fprintf(stderr, "monomial count %.6g exceeds exact double range\n", tot); }
        nmono = (size_t)tot;
        free(cnt);
    }
    fprintf(stderr, "DAG: %zu nodes, %zu edges, %zu ends; monomials %zu\n", nnodes, ne, endn.n, nmono);
    mkdir(argv[2], 0755);
    char *dir = argv[2];
    wr(dir, "type_root.u8", troot, 1, ntypes); wr(dir, "type_mask.u64", tmask, 8, ntypes);
    vtype = malloc(nvars * 4); vexit = malloc(nvars * 8);
    for (int t = 0; t < ntypes; t++) for (int e = 0; e < tnex[t]; e++) { vtype[vbase[t] + e] = t; vexit[vbase[t] + e] = texits[t][e]; }
    wr(dir, "var_type.i32", vtype, 4, nvars); wr(dir, "var_exit.u64", vexit, 8, nvars);
    wr(dir, "node_level.u8", nlevel, 1, nnodes);
    char nm[64];
    for (int L = 0; L < 6; L++) {
        snprintf(nm, 64, "e%d_src.i32", L); wr(dir, nm, esrc[L].a, 4, esrc[L].n);
        snprintf(nm, 64, "e%d_dst.i32", L); wr(dir, nm, edst[L].a, 4, edst[L].n);
        snprintf(nm, 64, "e%d_var.i32", L); wr(dir, nm, evar[L].a, 4, evar[L].n);
    }
    wr(dir, "end_node.i32", endn.a, 4, endn.n); wr(dir, "end_var.i32", endv.a, 4, endv.n);
    char path[4096]; snprintf(path, sizeof path, "%s/meta.txt", dir);
    FILE *m = fopen(path, "w");
    fprintf(m, "nW %d\nntypes %d\nnvars %d\nnnodes %zu\nnedges %zu\nnends %zu\nmonomials %zu\nroot_var %d\n",
            nW, ntypes, nvars, nnodes, ne, endn.n, nmono, vbase[0]);
    for (int L = 0; L < 6; L++) fprintf(m, "level%d %zu\n", L, esrc[L].n);
    fprintf(m, "Xmask %llu\n", (unsigned long long)Xmask);
    fclose(m);
    return 0;
}
