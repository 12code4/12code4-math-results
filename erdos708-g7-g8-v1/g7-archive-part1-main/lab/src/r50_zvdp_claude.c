/* r50_zvdp_claude.c -- R50 (referee of Entry 200): an independent implementation of the Theorem ZV DP on real 7-sets.
 * Claude Opus 5.5 agent, 2026-11-28.  Written from the definitions in notes/g7-partb-lane3-2026-11-claude.md
 * sections 2-3 (Lemma ZV, Lemma PV, Theorem ZV); shares no code with l3_zv_claude.py, zvenum_lane3_claude.c,
 * largeM_nfsample_claude.py or r47_typedp_claude.c.
 *
 * kappaV(G, E; h, L) = min over multisets {q_i} of composite divisors of G with prod q_i | G that are feasible
 *   (slacks s(q) = floor(L/q) - c(q), c(q) = min(h, min_{p|q} floor(E_p / v_p(q))), sorted ascending, s_(i) >= i)
 *   of  #pieces + Omega(G / prod q_i).   With E = infinity this is the W' cost kappa_L(G; h) of Lemma ZK / Peeling.
 * Search: depth-first over pieces taken in ascending-slack order (ties by list index, repeats allowed), the piece at
 *   position k+1 needs slack >= k+1; branch and bound with  cost >= k + ceil(Omega(rem) / maxOmega).
 * DP (Theorem ZV): H(0) = 0;  H(S) = min( g(|S|) [base, optional];
 *     min_a H(S-a) + min( max(1, kappa_L(r_S(a); H(S-a))), max(1, max_{D != 0, D <= v(r)} kappaV(G_D, e(S) - D; H(S-a))) );
 *     min_{T, 2 <= |T| <= tmax, T != S} H(S-T) + min( kappa_L(prod T; H(S-T)), max_{D != 0, D <= v(prod T)} kappaV(...) ) )
 *   e_p(S) = v_p(prod S);  r_S(a) = prod of p^{v_p(a)} over primes p of a dividing another element of S.
 * Staged as in the lane: peel sets {}, {2}, {2,3}, {2,3,4}; report H and the first stage with H <= 9 (9 = none).
 *
 * usage: r50_zvdp FILE [nobase] [zk]   (zk: control without ZV / PV, i.e. Theorem ZI)    FILE lines: "M a1 ... a7" (L = M = max);  output "M a1..a7 H h stage s"
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXP 12
#define INF 99
typedef long long ll;

static int np;                 /* primes of the current set */
static ll P[MAXP];
static int L;                  /* window length = max A */
static const int GB[8] = {0, 1, 2, 4, 5, 6, 8, INF};
static int use_base = 1;
static int zk_only = 0;   /* control: Theorem ZI (ZK steps, W' peels) without Lemmas ZV / PV */

typedef struct { int e[MAXP]; } V;

static int omegaV(const V *v) { int s = 0; for (int i = 0; i < np; i++) s += v->e[i]; return s; }

/* ---------- kappaV */
typedef struct { V v; int om; int slack; } Piece;
static Piece pc[4096];
static int npc;
static int kbest;

static ll valueV(const V *v) {     /* value, capped above L+1 */
    ll x = 1;
    for (int i = 0; i < np; i++) for (int k = 0; k < v->e[i]; k++) { x *= P[i]; if (x > L) return L + 1; }
    return x;
}
static int cmp_slack(const void *a, const void *b) {
    const Piece *x = a, *y = b;
    if (x->slack != y->slack) return x->slack - y->slack;
    return 0;
}
static void gen_div(const V *G, const int *E, int h, V *cur, int i) {
    if (i == np) {
        int om = omegaV(cur);
        if (om < 2) return;
        ll q = valueV(cur);
        if (q > L) return;
        int c = h;
        for (int j = 0; j < np; j++) if (cur->e[j]) {
            if (E) { int t = E[j] / cur->e[j]; if (t < c) c = t; }
        }
        int s = (int)(L / q) - c;
        if (s < 1) return;
        if (npc >= 4096) { fprintf(stderr, "too many pieces\n"); exit(2); }
        pc[npc].v = *cur; pc[npc].om = om; pc[npc].slack = s; npc++;
        return;
    }
    for (int k = 0; k <= G->e[i]; k++) { cur->e[i] = k; gen_div(G, E, h, cur, i + 1); }
    cur->e[i] = 0;
}
static int maxom_from[4097];
static void dfs(V *rem, int k, int j, int omrem) {
    int c0 = k + omrem;
    if (c0 < kbest) kbest = c0;
    if (j >= npc) return;
    int mo = maxom_from[j];
    if (mo >= 2) { int lb = k + (omrem + mo - 1) / mo; if (lb >= kbest) return; } else return;
    for (int t = j; t < npc; t++) {
        if (pc[t].slack < k + 1) continue;
        int ok = 1;
        for (int i = 0; i < np; i++) if (pc[t].v.e[i] > rem->e[i]) { ok = 0; break; }
        if (!ok) continue;
        for (int i = 0; i < np; i++) rem->e[i] -= pc[t].v.e[i];
        dfs(rem, k + 1, t, omrem - pc[t].om);
        for (int i = 0; i < np; i++) rem->e[i] += pc[t].v.e[i];
        if (kbest <= k + 1) return;  /* cannot beat: any further node has cost >= k+1 ... (only a speed cut) */
    }
}
/* E == NULL: infinite allowance (W' / ZK cost) */
static int kappaV(const V *G, const int *E, int h) {
    int om = omegaV(G);
    if (om == 0) return 0;
    npc = 0;
    V cur; memset(&cur, 0, sizeof cur);
    gen_div(G, E, h, &cur, 0);
    qsort(pc, npc, sizeof(Piece), cmp_slack);
    maxom_from[npc] = 0;
    for (int t = npc - 1; t >= 0; t--) maxom_from[t] = pc[t].om > maxom_from[t + 1] ? pc[t].om : maxom_from[t + 1];
    kbest = om;
    V rem = *G;
    dfs(&rem, 0, 0, om);
    return kbest;
}
/* max over the box 0 <= D <= Gmax, D != 0, of kappaV(G_D, eS - D; h); stops early once >= stop */
static int boxmax(const V *Gmax, const int *eS, int h, int stop) {
    if (zk_only) return INF;
    V D; memset(&D, 0, sizeof D);
    int best = 0;
    for (;;) {
        int i = 0;
        while (i < np && D.e[i] == Gmax->e[i]) { D.e[i] = 0; i++; }
        if (i == np) break;
        D.e[i]++;
        int E[MAXP];
        for (int j = 0; j < np; j++) E[j] = eS[j] - D.e[j];
        int k = kappaV(&D, E, h);
        if (k > best) { best = k; if (best >= stop) return best; }
    }
    return best;
}

/* ---------- DP */
static V el[7];
static int H[128];
static int dp(int n, int tmax) {
    H[0] = 0;
    for (int mask = 1; mask < (1 << n); mask++) {
        int m = __builtin_popcount(mask);
        int best = use_base ? GB[m] : INF;
        int eS[MAXP] = {0};
        for (int i = 0; i < n; i++) if (mask >> i & 1) for (int j = 0; j < np; j++) eS[j] += el[i].e[j];
        for (int a = 0; a < n; a++) {
            if (!(mask >> a & 1)) continue;
            int rest = mask & ~(1 << a);
            int hr = H[rest];
            if (hr + 1 >= best) continue;
            V r; memset(&r, 0, sizeof r);
            for (int j = 0; j < np; j++) if (el[a].e[j] && eS[j] > el[a].e[j]) r.e[j] = el[a].e[j];
            int zk = kappaV(&r, NULL, hr);
            if (zk < 1) zk = 1;
            int c = zk;
            if (c > 1) {
                int zv = boxmax(&r, eS, hr, c < best - hr ? c : best - hr);
                if (zv < 1) zv = 1;
                if (zv < c) c = zv;
            }
            if (hr + c < best) best = hr + c;
        }
        if (tmax >= 2) {
            for (int T = (mask - 1) & mask; T > 0; T = (T - 1) & mask) {
                int t = __builtin_popcount(T);
                if (t < 2 || t > tmax) continue;
                int rest = mask & ~T;
                int hr = H[rest];
                if (hr + 1 >= best) continue;
                V G; memset(&G, 0, sizeof G);
                for (int i = 0; i < n; i++) if (T >> i & 1) for (int j = 0; j < np; j++) G.e[j] += el[i].e[j];
                int c = kappaV(&G, NULL, hr);
                int stop = c < best - hr ? c : best - hr;
                int pv = boxmax(&G, eS, hr, stop);     /* D = 0 costs 0, so no max(1, .) here */
                if (pv < c) c = pv;
                if (hr + c < best) best = hr + c;
            }
        }
        H[mask] = best;
    }
    return H[(1 << n) - 1];
}

static void setup(ll *A, int n) {
    np = 0;
    ll mx = 0;
    for (int i = 0; i < n; i++) if (A[i] > mx) mx = A[i];
    L = (int)mx;
    for (int i = 0; i < n; i++) memset(&el[i], 0, sizeof(V));
    for (int i = 0; i < n; i++) {
        ll y = A[i];
        for (ll d = 2; d * d <= y; d++) while (y % d == 0) {
            int j; for (j = 0; j < np; j++) if (P[j] == d) break;
            if (j == np) { P[np++] = d; }
            el[i].e[j]++; y /= d;
        }
        if (y > 1) {
            int j; for (j = 0; j < np; j++) if (P[j] == y) break;
            if (j == np) { P[np++] = y; }
            el[i].e[j]++;
        }
        if (np > MAXP) { fprintf(stderr, "MAXP\n"); exit(2); }
    }
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    for (int i = 2; i < argc; i++) {
        if (!strcmp(argv[i], "nobase")) use_base = 0;
        if (!strcmp(argv[i], "zk")) zk_only = 1;
    }
    FILE *f = fopen(argv[1], "r");
    char line[512];
    ll A[7];
    int hist[12][5];
    memset(hist, 0, sizeof hist);
    long nsets = 0;
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#') continue;
        ll M;
        if (sscanf(line, "%lld %lld %lld %lld %lld %lld %lld %lld", &M, &A[0], &A[1], &A[2], &A[3], &A[4], &A[5], &A[6]) != 8) continue;
        setup(A, 7);
        if (L != M) { fprintf(stderr, "max != M at %lld\n", M); exit(2); }
        int h = INF, stage = 9;
        static const int TM[4] = {0, 2, 3, 4};
        for (int s = 0; s < 4; s++) {
            int v = dp(7, TM[s]);
            if (v < h) h = v;
            if (h <= 9) { stage = s; break; }
        }
        printf("%lld %lld %lld %lld %lld %lld %lld %lld H %d stage %d\n", M, A[0], A[1], A[2], A[3], A[4], A[5], A[6], h, stage);
        hist[h > 11 ? 11 : h][stage > 3 ? 4 : stage]++;
        nsets++;
    }
    printf("# r50_zvdp %s base %d zk_only %d: %ld sets; histogram H:stage0/1/2/3/none:", argv[1], use_base, zk_only, nsets);
    for (int h = 0; h < 12; h++) {
        int s = 0; for (int k = 0; k < 5; k++) s += hist[h][k];
        if (s) printf(" H%d:%d/%d/%d/%d/%d", h, hist[h][0], hist[h][1], hist[h][2], hist[h][3], hist[h][4]);
    }
    printf(" cpu %.1f\n", (double)clock() / CLOCKS_PER_SEC);
    return 0;
}
