/* Referee (ref1114): exact max of TV(A) over n-subsets A of GS(M; r) with M in A, by
 * depth-first branch and bound.  Written without reading the other implementations.
 *
 * Input (stdin), per M block:
 *   M K P n
 *   base valuations of M: P integers
 *   for each prime j: Emax_j  then mp_j[0..Emax_j]   (mp_j[e] = m_p(e; M), from the definition)
 *   K lines: d v_1 .. v_P   (elements of GS(M; r) \ {M})
 * Output per block:  M best nodes witness(d...)
 * Bound at node (i, k left, e): sum_j mp_j[min(Emax_j, e_j + top_k v_j among elems i..K-1)].
 * This is a valid upper bound since m_p is nondecreasing and any k-subset of the suffix
 * adds at most the top-k sum for each prime separately.  Prune when bound <= best.
 * Optional argv[1]: file of lines "M s".  Then the search for that M starts with best = s - 1
 * (no witness).  The result is still exact: if the true maximum is >= s the search finds a set
 * attaining it; if it is < s the search ends with no witness and prints best = -2 ("seed too
 * high"), which the driver treats as a failure.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXK 2000
#define MAXP 64
#define MAXN 32

static int M, K, P, n, need;
static int base[MAXP], Emax[MAXP];
static int *mp[MAXP];
static int val[MAXK][MAXP];
static long dval[MAXK];
static int *suf; /* suf[(i*P + j)*(need+1) + k] */
static int best, bestset[MAXN], cur[MAXN];
static long long nodes;

static inline int SUF(int i, int j, int k) { return suf[((long)i * P + j) * (need + 1) + k]; }

static int tv_of(const int *e) {
    int s = 0;
    for (int j = 0; j < P; j++) { int x = e[j] > Emax[j] ? Emax[j] : e[j]; s += mp[j][x]; }
    return s;
}

static void dfs(int i, int k, int *e) {
    nodes++;
    if (k == 0) {
        int t = tv_of(e);
        if (t > best) { best = t; memcpy(bestset, cur, sizeof(int) * need); }
        return;
    }
    if (K - i < k) return;
    int ub = 0;
    for (int j = 0; j < P; j++) {
        int x = e[j] + SUF(i, j, k);
        if (x > Emax[j]) x = Emax[j];
        ub += mp[j][x];
    }
    if (ub <= best) return;
    int e2[MAXP];
    for (int j = 0; j < P; j++) e2[j] = e[j] + val[i][j];
    cur[need - k] = i;
    dfs(i + 1, k - 1, e2);
    dfs(i + 1, k, e);
}

static int cmpdesc(const void *a, const void *b) { return *(const int *)b - *(const int *)a; }

static int seedM[100000], seedV[100000], nseed;
int main(int argc, char **argv) {
    if (argc > 1) { FILE *f = fopen(argv[1], "r"); if (!f) return 4;
        while (nseed < 100000 && fscanf(f, "%d %d", &seedM[nseed], &seedV[nseed]) == 2) nseed++; fclose(f); }
    while (scanf("%d %d %d %d", &M, &K, &P, &n) == 4) {
        need = n - 1;
        for (int j = 0; j < P; j++) if (scanf("%d", &base[j]) != 1) return 1;
        for (int j = 0; j < P; j++) {
            if (scanf("%d", &Emax[j]) != 1) return 1;
            mp[j] = malloc(sizeof(int) * (Emax[j] + 1));
            for (int e = 0; e <= Emax[j]; e++) if (scanf("%d", &mp[j][e]) != 1) return 1;
        }
        for (int i = 0; i < K; i++) {
            if (scanf("%ld", &dval[i]) != 1) return 1;
            for (int j = 0; j < P; j++) if (scanf("%d", &val[i][j]) != 1) return 1;
        }
        suf = calloc((size_t)(K + 1) * P * (need + 1), sizeof(int));
        int tmp[MAXK];
        for (int i = K - 1; i >= 0; i--)
            for (int j = 0; j < P; j++) {
                int c = 0;
                for (int t = i; t < K; t++) tmp[c++] = val[t][j];
                qsort(tmp, c, sizeof(int), cmpdesc);
                int s = 0;
                for (int k = 0; k <= need; k++) {
                    if (k > 0 && k - 1 < c) s += tmp[k - 1];
                    suf[((long)i * P + j) * (need + 1) + k] = s;
                }
            }
        best = -1; nodes = 0;
        int seeded = 0;
        for (int q = 0; q < nseed; q++) if (seedM[q] == M) { best = seedV[q] - 1; seeded = 1; }
        int e0[MAXP];
        memcpy(e0, base, sizeof(int) * P);
        int found = 0;
        if (K >= need) { int b0 = best; dfs(0, need, e0); found = best > b0; }
        if (seeded && !found) best = -2;
        printf("%d %d %lld", M, best, nodes);
        if (best >= 0) for (int t = 0; t < need; t++) printf(" %ld", dval[bestset[t]]);
        printf("\n");
        fflush(stdout);
        free(suf);
        for (int j = 0; j < P; j++) free(mp[j]);
    }
    return 0;
}
