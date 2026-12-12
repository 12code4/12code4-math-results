/* Referee (ref1114): exact max TV(A) over n-subsets A of GS(M; r) containing M.
 * Method: breadth-first DP over capped demand vectors with merging of equal states, pruned by
 * the minimum of two valid upper bounds on the best completion:
 *   (S) separate bound   sum_p m_p(e_p + Y_p),  Y_p = top-k sum of v_p over the remaining elements;
 *   (L) Lagrangian bound for multipliers lam_p >= 0 (fixed per M):
 *         sum_p max_{0<=y<=Y_p} [m_p(e_p + y) - lam_p*y]  +  top-k of w(d) = sum_p lam_p v_p(d)
 *       valid because for the true completion y_p = sum_{d in S'} v_p(d) <= Y_p and
 *       m_p(e_p+y_p) = [m_p(e_p+y_p) - lam_p y_p] + lam_p y_p.
 * lam is found per M by coordinate descent (env REF_NODESCENT: chord slopes only, a weaker bound
 * used as a cross-check of the pruning) on the root bound and rounded to multiples of 2^-12,
 * so every bound value is an exact dyadic rational in double precision.  A state is dropped
 * iff min(S, L) < best + 1 (TV is an integer).  best starts from a node-limited depth-first
 * search (its value is attained by an actual set) and rises as complete states are evaluated,
 * so the final best is the exact maximum.  Elements are processed in decreasing w, which makes
 * the top-k of w over the remaining elements a contiguous block (prefix sums).
 * Input: same format as tvmax_bb.c.  Output: M best seednodes seed=.. states=.. peak=.. witness.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define MAXK 256
#define MAXP 32
#define MAXN 32
#define W 4

static int M, K, P, n, need;
static int base[MAXP], Emax[MAXP];
static int *mp[MAXP];
static int val[MAXK][MAXP];
static long dval[MAXK];
static int *suf;
static double lam[MAXP], wv[MAXK], wpre[MAXK + 1];
static double *g[MAXP]; static int gY[MAXP]; /* g[j][e*(gY+1)+Y] */
static int best; static uint64_t bestbits[W];
static long long nodes, nodelimit;
static int cur[MAXN];

static inline int SUF(int i, int j, int k) { return suf[((long)i * P + j) * (need + 1) + k]; }
static inline int MP(int j, int e) { return mp[j][e > Emax[j] ? Emax[j] : e]; }

static void build_suf(void) {
    suf = calloc((size_t)(K + 1) * P * (need + 1), sizeof(int));
    for (int i = K - 1; i >= 0; i--)
        for (int j = 0; j < P; j++) {
            /* top-k of v_j over elements i..K-1: collect and partially sort */
            int tmp[MAXK]; int m = 0;
            for (int t = i; t < K; t++) tmp[m++] = val[t][j];
            for (int a = 0; a < m && a < need; a++) {      /* partial selection sort */
                int bi = a; for (int b = a + 1; b < m; b++) if (tmp[b] > tmp[bi]) bi = b;
                int x = tmp[a]; tmp[a] = tmp[bi]; tmp[bi] = x;
            }
            int s = 0;
            for (int k = 0; k <= need; k++) {
                if (k > 0 && k - 1 < m) s += tmp[k - 1];
                suf[((long)i * P + j) * (need + 1) + k] = s;
            }
        }
}

/* root Lagrangian value for given multipliers (elements in any order) */
static double lag_root(const double *l, const int *Y) {
    double tot = 0;
    for (int j = 0; j < P; j++) {
        double b = -1e18;
        for (int y = 0; y <= Y[j]; y++) { double v = MP(j, base[j] + y) - l[j] * y; if (v > b) b = v; }
        tot += b;
    }
    double w[MAXK];
    for (int t = 0; t < K; t++) { w[t] = 0; for (int j = 0; j < P; j++) w[t] += l[j] * val[t][j]; }
    for (int a = 0; a < need && a < K; a++) {
        int bi = a; for (int b = a + 1; b < K; b++) if (w[b] > w[bi]) bi = b;
        double x = w[a]; w[a] = w[bi]; w[bi] = x; tot += w[a];
    }
    return tot;
}

static double ub_state(int i, int k, const unsigned char *e) {
    double sep = 0, lg = wpre[i + k] - wpre[i];
    for (int j = 0; j < P; j++) {
        int Y = SUF(i, j, k);
        sep += MP(j, e[j] + Y);
        lg += g[j][(long)e[j] * (gY[j] + 1) + Y];
    }
    return sep < lg ? sep : lg;
}

static void dfs(int i, int k, unsigned char *e) {
    if (nodes++ > nodelimit) return;
    if (k == 0) {
        int s = 0; for (int j = 0; j < P; j++) s += MP(j, e[j]);
        if (s > best) { best = s; memset(bestbits, 0, sizeof bestbits);
            for (int t = 0; t < need; t++) bestbits[cur[t] >> 6] |= 1ULL << (cur[t] & 63); }
        return;
    }
    if (K - i < k) return;
    if (ub_state(i, k, e) < best + 1) return;
    unsigned char e2[MAXP];
    for (int j = 0; j < P; j++) { int y = e[j] + val[i][j]; e2[j] = y > Emax[j] ? Emax[j] : y; }
    cur[need - k] = i;
    dfs(i + 1, k - 1, e2);
    dfs(i + 1, k, e);
}

typedef struct { unsigned char c; unsigned char e[MAXP]; uint64_t bits[W]; } State;
typedef struct { State *s; long cap, cnt; long *slot; } Table;
static uint64_t hkey(const State *x) {
    uint64_t h = 1469598103934665603ULL ^ x->c;
    for (int j = 0; j < P; j++) { h ^= x->e[j]; h *= 1099511628211ULL; }
    h ^= h >> 29; h *= 0xbf58476d1ce4e5b9ULL; h ^= h >> 32; return h;
}
static void tinit(Table *t, long cap) {
    t->cap = cap; t->cnt = 0; t->s = malloc(sizeof(State) * (cap / 2 + 1));
    t->slot = malloc(sizeof(long) * cap); memset(t->slot, -1, sizeof(long) * cap);
}
static void tfree(Table *t) { free(t->s); free(t->slot); }
static void tinsert(Table *t, const State *x);
static void tgrow(Table *t) {
    Table nt; tinit(&nt, t->cap * 2);
    for (long q = 0; q < t->cnt; q++) tinsert(&nt, &t->s[q]);
    tfree(t); *t = nt;
}
static void tinsert(Table *t, const State *x) {
    if (2 * (t->cnt + 1) > t->cap) tgrow(t);
    uint64_t h = hkey(x); long m = t->cap - 1; long p = h & m;
    while (t->slot[p] >= 0) {
        State *y = &t->s[t->slot[p]];
        if (y->c == x->c && memcmp(y->e, x->e, P) == 0) return;
        p = (p + 1) & m;
    }
    t->slot[p] = t->cnt; t->s[t->cnt++] = *x;
}

static int ord_idx[MAXK];
static int cmpw(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    if (wv[x] != wv[y]) return wv[x] < wv[y] ? 1 : -1;
    return dval[x] < dval[y] ? 1 : -1;
}

int main(int argc, char **argv) {
    nodelimit = argc > 1 ? atoll(argv[1]) : 1000000;
    while (scanf("%d %d %d %d", &M, &K, &P, &n) == 4) {
        need = n - 1;
        if (K > MAXK || P > MAXP || need > MAXN) { fprintf(stderr, "too big\n"); return 3; }
        for (int j = 0; j < P; j++) if (scanf("%d", &base[j]) != 1) return 1;
        for (int j = 0; j < P; j++) {
            if (scanf("%d", &Emax[j]) != 1) return 1;
            if (Emax[j] > 255) { fprintf(stderr, "Emax\n"); return 3; }
            mp[j] = malloc(sizeof(int) * (Emax[j] + 1));
            for (int e = 0; e <= Emax[j]; e++) if (scanf("%d", &mp[j][e]) != 1) return 1;
        }
        for (int i = 0; i < K; i++) {
            if (scanf("%ld", &dval[i]) != 1) return 1;
            for (int j = 0; j < P; j++) if (scanf("%d", &val[i][j]) != 1) return 1;
        }
        best = -1; nodes = 0; memset(bestbits, 0, sizeof bestbits);
        long long tot = 0, peak = 0; double rootub = -1;
        if (K >= need) {
            /* multipliers: chord start, then coordinate descent */
            int Yr[MAXP];
            for (int j = 0; j < P; j++) {
                int tmp[MAXK]; for (int t = 0; t < K; t++) tmp[t] = val[t][j];
                int s = 0;
                for (int a = 0; a < need; a++) { int bi = a; for (int b = a + 1; b < K; b++) if (tmp[b] > tmp[bi]) bi = b;
                    int x = tmp[a]; tmp[a] = tmp[bi]; tmp[bi] = x; s += tmp[a]; }
                Yr[j] = s;
                lam[j] = Yr[j] ? (double)(MP(j, base[j] + Yr[j]) - MP(j, base[j])) / Yr[j] : 0;
            }
            double curv = lag_root(lam, Yr);
            double steps[] = {0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002};
            int nsteps = getenv("REF_NODESCENT") ? 0 : 7;   /* variant: chord multipliers only */
            for (int si = 0; si < nsteps; si++) {
                int imp = 1;
                while (imp) { imp = 0;
                    for (int j = 0; j < P; j++) for (int sg = -1; sg <= 1; sg += 2) {
                        double old = lam[j]; double nv = old + sg * steps[si]; if (nv < 0) nv = 0;
                        lam[j] = nv; double v = lag_root(lam, Yr);
                        if (v < curv - 1e-12) { curv = v; imp = 1; } else lam[j] = old;
                    }
                }
            }
            for (int j = 0; j < P; j++) lam[j] = round(lam[j] * 4096.0) / 4096.0;
            rootub = lag_root(lam, Yr);
            /* reorder elements by decreasing weight */
            for (int t = 0; t < K; t++) { wv[t] = 0; for (int j = 0; j < P; j++) wv[t] += lam[j] * val[t][j]; ord_idx[t] = t; }
            qsort(ord_idx, K, sizeof(int), cmpw);
            int nv2[MAXK][MAXP]; long nd[MAXK]; double nw[MAXK];
            for (int t = 0; t < K; t++) { memcpy(nv2[t], val[ord_idx[t]], sizeof(int) * P); nd[t] = dval[ord_idx[t]]; nw[t] = wv[ord_idx[t]]; }
            for (int t = 0; t < K; t++) { memcpy(val[t], nv2[t], sizeof(int) * P); dval[t] = nd[t]; wv[t] = nw[t]; }
            wpre[0] = 0; for (int t = 0; t < K; t++) wpre[t + 1] = wpre[t] + wv[t];
            build_suf();
            for (int j = 0; j < P; j++) {
                gY[j] = SUF(0, j, need);
                g[j] = malloc(sizeof(double) * (Emax[j] + 1) * (gY[j] + 1));
                for (int e = 0; e <= Emax[j]; e++) {
                    double b = -1e18;
                    for (int Y = 0; Y <= gY[j]; Y++) {
                        double v = MP(j, e + Y) - lam[j] * Y; if (v > b) b = v;
                        g[j][(long)e * (gY[j] + 1) + Y] = b;
                    }
                }
            }
            unsigned char e0[MAXP];
            for (int j = 0; j < P; j++) e0[j] = base[j] > Emax[j] ? Emax[j] : base[j];
            dfs(0, need, e0);
            Table A; tinit(&A, 1 << 10);
            State s0; memset(&s0, 0, sizeof s0); memcpy(s0.e, e0, P);
            tinsert(&A, &s0);
            for (int i = 0; i <= K; i++) {
                Table B; tinit(&B, 1 << 10);
                for (long q = 0; q < A.cnt; q++) {
                    State *x = &A.s[q]; int k = need - x->c;
                    if (k == 0) { int t = 0; for (int j = 0; j < P; j++) t += MP(j, x->e[j]);
                        if (t > best) { best = t; memcpy(bestbits, x->bits, sizeof bestbits); } continue; }
                    if (i == K || K - i < k) continue;
                    if (ub_state(i, k, x->e) < best + 1) continue;
                    tinsert(&B, x);
                    State z = *x; z.c++;
                    for (int j = 0; j < P; j++) { int y = z.e[j] + val[i][j]; z.e[j] = y > Emax[j] ? Emax[j] : y; }
                    z.bits[i >> 6] |= 1ULL << (i & 63);
                    tinsert(&B, &z);
                }
                tot += A.cnt; if (A.cnt > peak) peak = A.cnt;
                tfree(&A); A = B;
                if (i == K) { tfree(&A); break; }
            }
            free(suf); for (int j = 0; j < P; j++) free(g[j]);
        }
        printf("%d %d %lld rootUB=%.3f states=%lld peak=%lld", M, best, nodes, rootub, tot, peak);
        if (best >= 0) for (int t = 0; t < K; t++) if (bestbits[t >> 6] >> (t & 63) & 1) printf(" %ld", dval[t]);
        printf("\n"); fflush(stdout);
        for (int j = 0; j < P; j++) free(mp[j]);
    }
    return 0;
}
