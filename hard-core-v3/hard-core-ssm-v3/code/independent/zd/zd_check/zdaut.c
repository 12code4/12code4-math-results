/* zdaut.c -- independent lumped suffix automaton for the recency-frame rank rule on Z^d.
 * usage: zdaut d K "rank string (4d+1 ints)" [dumpfile|-] [N_an]
 * Root = state 0 (empty suffix). States = B_d-orbits of trimmed stored step strings,
 * canonical form canon_key (reverse scan). Transitions counted with multiplicity (all 2d steps tried).
 */
#include "zdcommon.h"
#include <time.h>

static uint64_t *keys; static size_t nkeys, capkeys;
static uint32_t *htab; static size_t hcap; /* stores id+1 */
static uint64_t *offs; static size_t capoffs;
static uint32_t *tg; static size_t ntg, captg;

static inline uint64_t hmix(uint64_t x) { x ^= x >> 31; x *= 0x7fb5d329728ea185ULL; x ^= x >> 27; x *= 0x81dadef4bc2dd44dULL; x ^= x >> 33; return x; }
static void hrehash(size_t ncap) {
    uint32_t *nt = calloc(ncap, sizeof(uint32_t)); if (!nt) { perror("calloc"); exit(1); }
    for (size_t i = 0; i < nkeys; i++) { size_t h = hmix(keys[i]) & (ncap - 1); while (nt[h]) h = (h + 1) & (ncap - 1); nt[h] = (uint32_t)(i + 1); }
    free(htab); htab = nt; hcap = ncap;
}
static uint32_t lookup_insert(uint64_t key) {
    if ((nkeys + 1) * 10 > hcap * 6) hrehash(hcap * 2);
    size_t h = hmix(key) & (hcap - 1);
    while (htab[h]) { uint32_t id = htab[h] - 1; if (keys[id] == key) return id; h = (h + 1) & (hcap - 1); }
    if (nkeys == capkeys) { capkeys *= 2; keys = realloc(keys, capkeys * sizeof(uint64_t)); if (!keys) { perror("realloc"); exit(1); } }
    keys[nkeys] = key; htab[h] = (uint32_t)(nkeys + 1);
    return (uint32_t)(nkeys++);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: zdaut d K ranks [dump|-] [N]\n"); return 1; }
    D = atoi(argv[1]); K = atoi(argv[2]);
    BITS = D <= 3 ? 3 : 4;
    if (D < 2 || D > MAXD || K < 2 || BITS * (K - 1) > 64) { fprintf(stderr, "bad d/K\n"); return 1; }
    if (parse_ranks(argv[3])) return 1;
    const char *dump = argc > 4 ? argv[4] : "-";
    int NAN_ = argc > 5 ? atoi(argv[5]) : 12;
    build_ck();
    clock_t c0 = clock();
    capkeys = 1 << 20; keys = malloc(capkeys * 8); hcap = 1 << 21; htab = calloc(hcap, 4);
    capoffs = 1 << 20; offs = malloc(capoffs * 8); captg = 1 << 22; tg = malloc(captg * 4);
    lookup_insert(0); /* root */
    size_t cur = 0; offs[0] = 0;
    int t[MAXL + 1], nt[MAXL + 1];
    while (cur < nkeys) {
        int L = decode_key(keys[cur], t);
        for (int e = 0; e < 2 * D; e++) {
            int nL;
            if (L == 0) { nt[0] = e; nL = 1; }
            else if (!step_fn(t, L, e, nt, &nL)) continue;
            uint32_t id = lookup_insert(canon_key(nt, nL));
            if (ntg == captg) { captg *= 2; tg = realloc(tg, captg * 4); if (!tg) { perror("realloc"); exit(1); } }
            tg[ntg++] = id;
        }
        cur++;
        if (cur + 1 >= capoffs) { capoffs *= 2; offs = realloc(offs, capoffs * 8); if (!offs) { perror("realloc"); exit(1); } }
        offs[cur] = ntg;
    }
    size_t N = nkeys;
    double secs = (double)(clock() - c0) / CLOCKS_PER_SEC;
    printf("d=%d K=%d ranks=\"%s\"\n", D, K, argv[3]);
    printf("states (incl. root) = %zu\n", N);
    printf("transitions with multiplicity = %zu\n", ntg);
    /* distinct (state,target) pairs */
    size_t distinct = 0;
    for (size_t s = 0; s < N; s++) {
        uint32_t loc[2 * MAXD]; int n = 0;
        for (uint64_t k = offs[s]; k < offs[s + 1]; k++) { int dup = 0; for (int i = 0; i < n; i++) if (loc[i] == tg[k]) dup = 1; if (!dup) loc[n++] = tg[k]; }
        distinct += n;
    }
    printf("distinct (state,target) pairs = %zu\n", distinct);
    size_t hist[2 * MAXD + 1] = {0};
    for (size_t s = 1; s < N; s++) hist[offs[s + 1] - offs[s]]++;
    printf("degree histogram (non-root):");
    for (int i = 0; i <= 2 * D; i++) printf(" %d:%zu", i, hist[i]);
    printf("  root deg %llu\n", (unsigned long long)(offs[1] - offs[0]));
    printf("build cpu seconds = %.1f\n", secs);
    /* a_n */
    uint64_t *a = calloc(N, 8), *b = calloc(N, 8); a[0] = 1;
    printf("a_n:");
    for (int n = 1; n <= NAN_; n++) {
        memset(b, 0, N * 8);
        for (size_t s = 0; s < N; s++) if (a[s]) for (uint64_t k = offs[s]; k < offs[s + 1]; k++) b[tg[k]] += a[s];
        uint64_t *tmp = a; a = b; b = tmp;
        unsigned __int128 tot = 0; for (size_t s = 0; s < N; s++) tot += a[s];
        printf(" %llu", (unsigned long long)tot);
    }
    printf("\n");
    free(a); free(b);
    if (strcmp(dump, "-")) {
        FILE *f = fopen(dump, "wb"); if (!f) { perror("dump"); return 1; }
        fwrite("ZDCK1\0\0\0", 1, 8, f);
        int32_t hd[2] = {D, K}; fwrite(hd, 4, 2, f);
        uint64_t nn = N, mm = ntg; fwrite(&nn, 8, 1, f); fwrite(&mm, 8, 1, f);
        fwrite(offs, 8, N + 1, f); fwrite(tg, 4, ntg, f); fclose(f);
        printf("dump written: %s\n", dump);
    }
    return 0;
}
