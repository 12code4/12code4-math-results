/* refg7m_enum_m2_claude.c -- referee R29 (Entry 161), machine 2. Own code.
 * Enumerates EVERY choice of 6 distinct pool elements with at most one "low" element and writes
 * the DISTINCT vectors (sum of the 6 pool vectors + the vector of M) as raw int8 records of R bytes.
 * No Pareto pruning, no DP: plain enumeration with a hash set.
 * Input (stdin): "R N", then N lines "low v_1 .. v_R", then one line "m_1 .. m_R".
 * Output: binary file argv[1]; a summary line on stdout.
 * Build: gcc -O2 -o refg7m_enum_m2_claude refg7m_enum_m2_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXR 12
static int R, N;
static int low[256];
static int8_t v[256][MAXR], mv[MAXR];
static uint64_t hcap, hn;
static int8_t *keys;      /* hcap * R */
static unsigned char *occ;
static long long nsets;

static uint64_t hsh(const int8_t *x) {
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < R; i++) { h ^= (uint8_t)x[i]; h *= 1099511628211ULL; }
    return h;
}
static void grow(void);
static void insert(const int8_t *x) {
    if (2 * (hn + 1) > hcap) grow();
    uint64_t h = hsh(x) & (hcap - 1);
    while (occ[h]) {
        if (!memcmp(keys + h * R, x, R)) return;
        h = (h + 1) & (hcap - 1);
    }
    occ[h] = 1; memcpy(keys + h * R, x, R); hn++;
}
static void grow(void) {
    uint64_t oc = hcap; int8_t *ok = keys; unsigned char *oo = occ;
    hcap = oc ? 2 * oc : (1u << 20);
    keys = malloc(hcap * R); occ = calloc(hcap, 1); hn = 0;
    for (uint64_t i = 0; i < oc; i++) if (oo[i]) insert(ok + i * R);
    free(ok); free(oo);
}

static int8_t acc[7][MAXR];
static void rec(int start, int depth, int nlow) {
    if (depth == 6) {
        int8_t x[MAXR];
        for (int i = 0; i < R; i++) x[i] = acc[6][i] + mv[i];
        nsets++;
        insert(x);
        return;
    }
    for (int a = start; a <= N - (6 - depth); a++) {
        if (nlow + low[a] > 1) continue;
        for (int i = 0; i < R; i++) acc[depth + 1][i] = acc[depth][i] + v[a][i];
        rec(a + 1, depth + 1, nlow + low[a]);
    }
}

int main(int argc, char **argv) {
    if (argc < 2 || scanf("%d %d", &R, &N) != 2 || R > MAXR || N > 256) return 1;
    for (int a = 0; a < N; a++) {
        if (scanf("%d", &low[a]) != 1) return 1;
        for (int i = 0; i < R; i++) { int x; if (scanf("%d", &x) != 1) return 1; v[a][i] = (int8_t)x; }
    }
    for (int i = 0; i < R; i++) { int x; if (scanf("%d", &x) != 1) return 1; mv[i] = (int8_t)x; }
    grow();
    memset(acc, 0, sizeof acc);
    rec(0, 0, 0);
    FILE *f = fopen(argv[1], "wb");
    for (uint64_t i = 0; i < hcap; i++) if (occ[i]) fwrite(keys + i * R, 1, R, f);
    fclose(f);
    printf("sets %lld distinct %llu\n", nsets, (unsigned long long)hn);
    return 0;
}
