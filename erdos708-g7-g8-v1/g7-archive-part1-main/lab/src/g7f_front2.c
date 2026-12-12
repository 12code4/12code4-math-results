/* g7f_front2.c -- 0/1 knapsack with exact Pareto pruning for the fine frontier of g7f_front2.py
 * (notes/g7-frontier-2026-11-claude.md).  Own code.
 *
 *   gcc -O2 -o g7f_front2 g7f_front2.c
 *   ./g7f_front2 < input > frontier
 * Input:  "R NSEL" (number of pool elements to choose, 6), "N" pool size, then N lines
 *         "low v_1 ... v_R" (low = 1 if the element lies in (M/9, M/7], at most one allowed),
 *         and one line "m_1 ... m_R" (the vector of M, added to every final state).
 * Output: the Pareto-maximal vectors of {sum of NSEL distinct pool vectors with <= 1 low one} + m,
 *         one per line, then "END count".
 * Pruning is exact: if s <= s' componentwise then s + v <= s' + v, and the low flag is part of the
 * label, so a dominated partial state never yields a final state that is not dominated.
 * Pareto union of two antichains A, B: keep a in A unless some b in B has b >= a, keep b in B
 * unless some a in A has a >= b and a != b (equal vectors kept once, from A).  Domination queries
 * use per-coordinate threshold bitsets (exact).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXR 16
static int R;
typedef struct { int n, cap; int8_t *v; } Set;   /* n vectors of length R */

static void push(Set *s, const int8_t *x) {
    if (s->n == s->cap) { s->cap = s->cap ? 2 * s->cap : 64; s->v = realloc(s->v, (size_t)s->cap * R); }
    memcpy(s->v + (size_t)s->n * R, x, R);
    s->n++;
}

/* index of an antichain: bits[i][x] = bitset of members with coord i >= x */
typedef struct { int n, W, maxv[MAXR]; uint64_t **bits[MAXR]; } Index;

static void build(Index *ix, const Set *s) {
    ix->n = s->n; ix->W = (s->n + 63) / 64;
    for (int i = 0; i < R; i++) {
        int mv = 0;
        for (int a = 0; a < s->n; a++) if (s->v[(size_t)a * R + i] > mv) mv = s->v[(size_t)a * R + i];
        ix->maxv[i] = mv;
        ix->bits[i] = malloc(sizeof(uint64_t *) * (mv + 2));
        for (int x = 0; x <= mv + 1; x++) ix->bits[i][x] = calloc(ix->W ? ix->W : 1, 8);
        for (int a = 0; a < s->n; a++) {
            int c = s->v[(size_t)a * R + i];
            for (int x = 0; x <= c; x++) ix->bits[i][x][a >> 6] |= 1ULL << (a & 63);
        }
    }
}
static void freeix(Index *ix) {
    for (int i = 0; i < R; i++) { for (int x = 0; x <= ix->maxv[i] + 1; x++) free(ix->bits[i][x]); free(ix->bits[i]); }
}
/* is there a member y >= x (if strict_neq, additionally y != x)? */
static uint64_t tmpw[1 << 16];
static int dominated(const Index *ix, const Set *s, const int8_t *x, int strict_neq) {
    if (!ix->n) return 0;
    for (int i = 0; i < R; i++) if (x[i] > ix->maxv[i]) return 0;
    int W = ix->W;
    uint64_t *t = W <= (1 << 16) ? tmpw : malloc(8 * W);
    memcpy(t, ix->bits[0][x[0]], 8 * W);
    for (int i = 1; i < R; i++) { const uint64_t *b = ix->bits[i][x[i]]; for (int w = 0; w < W; w++) t[w] &= b[w]; }
    int res = 0;
    for (int w = 0; w < W && !res; w++) {
        uint64_t m = t[w];
        while (m) {
            int a = w * 64 + __builtin_ctzll(m);
            m &= m - 1;
            if (!strict_neq || memcmp(s->v + (size_t)a * R, x, R)) { res = 1; break; }
        }
    }
    if (t != tmpw) free(t);
    return res;
}

static Set punion(Set *A, Set *B) {   /* both antichains; result antichain; frees A, B */
    Set out = {0, 0, NULL};
    Index ia, ib;
    build(&ia, A); build(&ib, B);
    for (int a = 0; a < A->n; a++) if (!dominated(&ib, B, A->v + (size_t)a * R, 1)) push(&out, A->v + (size_t)a * R);
    for (int b = 0; b < B->n; b++) if (!dominated(&ia, A, B->v + (size_t)b * R, 0)) push(&out, B->v + (size_t)b * R);
    freeix(&ia); freeix(&ib);
    free(A->v); free(B->v);
    return out;
}
/* B = A + v is an antichain if A is; note equal vectors from A may dominate strictly: handled */

static Set dc(Set *all, int lo, int hi) {   /* Pareto of members lo..hi-1 of all (distinct) */
    Set out = {0, 0, NULL};
    if (hi - lo == 1) { push(&out, all->v + (size_t)lo * R); return out; }
    int mid = (lo + hi) / 2;
    Set a = dc(all, lo, mid), b = dc(all, mid, hi);
    return punion(&a, &b);
}

int main(int argc, char **argv) {
    int nsel, N;
    if (argc > 1 && !strcmp(argv[1], "--pareto")) {   /* "R N" then N vectors: print the maximal ones */
        if (scanf(" %d %d", &R, &N) != 2) return 1;
        Set all = {0, 0, NULL};
        int8_t x8[MAXR];
        for (int a = 0; a < N; a++) { for (int i = 0; i < R; i++) { int x; if (scanf("%d", &x) != 1) return 1; x8[i] = (int8_t)x; } push(&all, x8); }
        Set fin = {0, 0, NULL};
        if (N) fin = dc(&all, 0, N);
        for (int s = 0; s < fin.n; s++) { for (int i = 0; i < R; i++) printf(i ? " %d" : "%d", fin.v[(size_t)s * R + i]); printf("\n"); }
        printf("END %d\n", fin.n);
        return 0;
    }
    if (scanf(" R %d", &nsel) != 1) return 1;
    if (scanf(" %d %d", &R, &N) != 2) return 1;
    int *low = malloc(sizeof(int) * N);
    int8_t (*v)[MAXR] = malloc(sizeof(*v) * N);
    for (int a = 0; a < N; a++) {
        scanf("%d", &low[a]);
        for (int i = 0; i < R; i++) { int x; scanf("%d", &x); v[a][i] = (int8_t)x; }
    }
    int8_t m[MAXR];
    for (int i = 0; i < R; i++) { int x; scanf("%d", &x); m[i] = (int8_t)x; }
    Set st[16][2];
    memset(st, 0, sizeof st);
    int8_t zero[MAXR] = {0};
    push(&st[0][0], zero);
    int8_t buf[MAXR];
    for (int a = 0; a < N; a++) {
        for (int j = nsel - 1; j >= 0; j--)
            for (int l0 = 0; l0 < 2; l0++) {
                if (!st[j][l0].n) continue;
                int l1 = l0 + low[a];
                if (l1 > 1) continue;
                Set nw = {0, 0, NULL};
                for (int s = 0; s < st[j][l0].n; s++) {
                    for (int i = 0; i < R; i++) buf[i] = st[j][l0].v[(size_t)s * R + i] + v[a][i];
                    push(&nw, buf);
                }
                st[j + 1][l1] = punion(&st[j + 1][l1], &nw);
            }
    }
    Set f0 = {0, 0, NULL}, f1 = {0, 0, NULL};
    for (int s = 0; s < st[nsel][0].n; s++) { for (int i = 0; i < R; i++) buf[i] = st[nsel][0].v[(size_t)s * R + i] + m[i]; push(&f0, buf); }
    for (int s = 0; s < st[nsel][1].n; s++) { for (int i = 0; i < R; i++) buf[i] = st[nsel][1].v[(size_t)s * R + i] + m[i]; push(&f1, buf); }
    Set fin = punion(&f0, &f1);
    for (int s = 0; s < fin.n; s++) {
        for (int i = 0; i < R; i++) printf(i ? " %d" : "%d", fin.v[(size_t)s * R + i]);
        printf("\n");
    }
    printf("END %d\n", fin.n);
    return 0;
}
