/* Referee (independent) exact max-over-windows solver for Erdos #708 h(A, I).
 *
 * For a set A (max M) and threshold T, decide whether some block I of M consecutive
 * positive integers has h(A,I) > T (decision mode), or compute max_I h(A,I) (max mode).
 *
 * Window model.  I = {x+1, ..., x+M}.  h depends only on the capped valuations
 * min(v_p(t), e_p), t in I, p | prod A, e_p = v_p(prod A).  For each prime p let K be largest
 * with p^K <= M and c = min(e_p, K+1).  The capped pattern for p is determined by x mod p^e_p;
 * positions of multiples of p^j, j <= K, are determined by x mod p^K, and at most one element
 * of I is divisible by p^(K+1).  Raising its valuation above K+1 can only lower h, and the
 * value exactly K+1 is attained by a suitable lift of x mod p^(K+2).  So the max over windows
 * equals the max over residue tuples (x mod p^c)_p, each realised by CRT, of the min cover with
 * valuations min(v_p(x+i), c).
 *
 * Search: DFS over primes; at a node with primes 0..l fixed, an upper bound for every
 * completion is UB = cover(primes 0..l) + sum_{j>l} H_j, where H_j = max over windows of the
 * single-prime cover number (union of covers is a cover).  If UB <= best, prune.
 * Leaves: exact min cover by branch and bound.
 *
 * usage: ref_hmax T [max]   reads lines "a1 a2 ... an" on stdin (M = max)
 * prints per line: maxh (max mode) or "OK"/"FAIL h x-residues..." (decision mode, best=T).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef ORDER
#define ORDER 0
#endif
#define MAXP 16
#define MAXM 8000
#define MAXT 4096

static int np, P[MAXP], E[MAXP], C[MAXP], R[MAXP], Hs[MAXP], M;
static unsigned char V[MAXP][MAXM + 1];   /* current valuations per fixed prime */
static int resid[MAXP];
static long long nodes, leaves;
static int best;                           /* we look for windows with h > best */
static int found_any;
static int decision_mode;

static int ipow(int p, int c) { int r = 1; while (c--) r *= p; return r; }

static void fill(int j, int x) {           /* valuations of prime j for residue x */
    int p = P[j], c = C[j], m = R[j];
    for (int i = 1; i <= M; i++) {
        int t = (x + i) % m, v = 0;
        if (t == 0) v = c; else { while (t % p == 0) { t /= p; v++; } if (v > c) v = c; }
        V[j][i] = (unsigned char)v;
    }
}

/* ---------- exact cover on primes 0..L-1 ---------- */
static int TL;                       /* number of primes considered */
static int nty, tyv[MAXT][MAXP], tycnt[MAXT];
static long long dfs_nodes, dfs_limit;
static int dfs_abort;

static void build_types(int L) {
    nty = 0;
    static int key[MAXM + 1];
    for (int i = 1; i <= M; i++) {
        int nz = 0; for (int j = 0; j < L; j++) if (V[j][i]) nz = 1;
        if (!nz) continue;
        int t;
        for (t = 0; t < nty; t++) {
            int same = 1; for (int j = 0; j < L; j++) if (tyv[t][j] != V[j][i]) { same = 0; break; }
            if (same) break;
        }
        if (t == nty) { for (int j = 0; j < L; j++) tyv[t][j] = V[j][i]; tycnt[t] = 0; nty++; if (nty >= MAXT) { fprintf(stderr, "MAXT\n"); exit(1); } }
        tycnt[t]++;
        key[i] = t;
    }
}

/* least number of available elements to give prime j mass >= rem (largest first) */
static int need_j(int j, int rem) {
    if (rem <= 0) return 0;
    int cnt[64]; memset(cnt, 0, sizeof cnt);
    for (int t = 0; t < nty; t++) if (tycnt[t] > 0 && tyv[t][j] > 0) cnt[tyv[t][j]] += tycnt[t];
    int k = 0;
    for (int v = 63; v >= 1 && rem > 0; v--) {
        while (cnt[v] > 0 && rem > 0) { rem -= v; cnt[v]--; k++; }
    }
    return rem > 0 ? 1000 : k;
}

static int cover_dfs(int *rem, int budget) {
    if (dfs_abort) return 0;
    if (++dfs_nodes > dfs_limit && dfs_limit > 0) { dfs_abort = 1; return 0; }
    int jbest = -1, nb = -1, tot = 0;
    for (int j = 0; j < TL; j++) {
        if (rem[j] <= 0) continue;
        int k = need_j(j, rem[j]);
        if (k > budget) return 0;
        if (k > nb) { nb = k; jbest = j; }
        tot += rem[j];
    }
    if (jbest < 0) return 1;
    if (budget <= 0) return 0;
    /* mass bound: each element contributes at most maxgain */
    int maxgain = 0;
    for (int t = 0; t < nty; t++) if (tycnt[t] > 0) {
        int g = 0; for (int j = 0; j < TL; j++) { int v = tyv[t][j]; g += v < rem[j] ? v : (rem[j] > 0 ? rem[j] : 0); }
        if (g > maxgain) maxgain = g;
    }
    if (maxgain * budget < tot) return 0;
    /* candidates: types with v_jbest > 0, ordered by gain desc */
    int cand[MAXT], gain[MAXT], nc = 0;
    for (int t = 0; t < nty; t++) if (tycnt[t] > 0 && tyv[t][jbest] > 0) {
        int g = 0; for (int j = 0; j < TL; j++) { int v = tyv[t][j]; g += v < rem[j] ? v : (rem[j] > 0 ? rem[j] : 0); }
        cand[nc] = t; gain[nc] = g; nc++;
    }
    for (int a = 1; a < nc; a++) { int t = cand[a], g = gain[a], b = a - 1; while (b >= 0 && gain[b] < g) { cand[b + 1] = cand[b]; gain[b + 1] = gain[b]; b--; } cand[b + 1] = t; gain[b + 1] = g; }
    int saved[MAXT], ok = 0, done = 0;
    for (int a = 0; a < nc && !ok; a++) {
        int t = cand[a];
        int nrem[MAXP]; for (int j = 0; j < TL; j++) nrem[j] = rem[j] - tyv[t][j];
        tycnt[t]--;
        ok = cover_dfs(nrem, budget - 1);
        tycnt[t]++;
        saved[a] = tycnt[t]; tycnt[t] = 0;          /* exclude type t in later branches */
        done = a + 1;
    }
    for (int a = done - 1; a >= 0; a--) tycnt[cand[a]] = saved[a];
    return ok;
}

/* decide cover of primes 0..L-1 with <= budget elements; limit<=0 means exact */
static int can_cover(int L, int budget, long long limit, int *aborted) {
    TL = L; build_types(L);
    int rem[MAXP]; for (int j = 0; j < L; j++) rem[j] = E[j];
    dfs_nodes = 0; dfs_limit = limit; dfs_abort = 0;
    int ok = cover_dfs(rem, budget);
    if (aborted) *aborted = dfs_abort;
    return ok;
}

/* greedy cover size on primes 0..L-1 */
static int greedy(int L, int mode) {
    int rem[MAXP], k = 0, left = 0;
    static unsigned char used[MAXM + 1]; memset(used, 0, M + 1);
    for (int j = 0; j < L; j++) { rem[j] = E[j]; if (rem[j] > 0) left++; }
    while (left > 0) {
        double bs = -1; int bi = -1;
        for (int i = 1; i <= M; i++) if (!used[i]) {
            double s = 0;
            for (int j = 0; j < L; j++) if (rem[j] > 0 && V[j][i]) {
                int g = V[j][i] < rem[j] ? V[j][i] : rem[j];
                s += mode == 0 ? (double)g / rem[j] : (mode == 1 ? g : (double)g / E[j]);
            }
            if (s > bs) { bs = s; bi = i; }
        }
        if (bs <= 0) return 1000;
        used[bi] = 1; k++;
        for (int j = 0; j < L; j++) if (rem[j] > 0) { rem[j] -= V[j][bi]; if (rem[j] <= 0) left--; }
    }
    return k;
}

static int exact_h(int L) {
    int lo = 0;
    for (int b = lo; b < 200; b++) if (can_cover(L, b, 0, NULL)) return b;
    return 1000;
}

static int fail_res[MAXP];

static void search(int l) {
    for (int x = 0; x < R[l]; x++) {
        if (l == 0) {   /* window reflection t -> -t maps residue x to -x-M-1; h is invariant */
            int sx = (int)((((long long)(-x - M - 1)) % R[0] + R[0]) % R[0]);
            if (sx < x) continue;
        }
        resid[l] = x;
        fill(l, x);
        int rest = 0; for (int j = l + 1; j < np; j++) rest += Hs[j];
        if (l < np - 1) {
            int g = greedy(l + 1, 0); int g1 = greedy(l + 1, 1); if (g1 < g) g = g1; g1 = greedy(l + 1, 2); if (g1 < g) g = g1;
            if (g + rest <= best) { nodes++; continue; }
            int ab = 0;
            if (best - rest >= 0 && can_cover(l + 1, best - rest, 20000, &ab)) { nodes++; continue; }
            nodes++;
            search(l + 1);
        } else {
            leaves++;
            int g = greedy(np, 0); int g1 = greedy(np, 1); if (g1 < g) g = g1; g1 = greedy(np, 2); if (g1 < g) g = g1;
            if (g <= best) continue;
            if (can_cover(np, best, 0, NULL)) continue;
            int h = exact_h(np);
            if (h > best) {
                best = h; found_any = 1;
                for (int j = 0; j < np; j++) fail_res[j] = resid[j];
                if (decision_mode) return;
            }
        }
        if (decision_mode && found_any) return;
    }
}

int main(int argc, char **argv) {
    int T = atoi(argv[1]);
    int maxmode = argc > 2 && !strcmp(argv[2], "max");
    decision_mode = !maxmode;
    char line[100000];
    while (fgets(line, sizeof line, stdin)) {
        long a[64]; int n = 0; char *s = line, *end;
        for (;;) { long v = strtol(s, &end, 10); if (end == s) break; a[n++] = v; s = end; }
        if (n == 0) continue;
        M = 0; for (int i = 0; i < n; i++) if (a[i] > M) M = (int)a[i];
        if (M > MAXM) { fprintf(stderr, "M too big\n"); return 1; }
        /* factor */
        np = 0;
        int ex[1000]; memset(ex, 0, sizeof ex);
        for (int i = 0; i < n; i++) {
            long t = a[i];
            for (int p = 2; p < 1000; p++) while (t % p == 0) { t /= p; ex[p]++; }
            if (t != 1) { fprintf(stderr, "large prime factor\n"); return 1; }
        }
        for (int p = 2; p < 1000; p++) if (ex[p]) {
            int K = 0; long pk = p; while (pk <= M) { K++; pk *= p; }
            P[np] = p; E[np] = ex[p]; C[np] = ex[p] < K + 1 ? ex[p] : K + 1; R[np] = ipow(p, C[np]); np++;
        }
        /* order primes: by decreasing H (computed below), ties smaller p first */
        for (int j = 0; j < np; j++) {
            int hb = 0;
            for (int x = 0; x < R[j]; x++) {
                fill(j, x);
                int cnt[64]; memset(cnt, 0, sizeof cnt);
                for (int i = 1; i <= M; i++) cnt[V[j][i]]++;
                int rem = E[j], k = 0;
                for (int v = 63; v >= 1 && rem > 0; v--) while (cnt[v] > 0 && rem > 0) { rem -= v; cnt[v]--; k++; }
                if (rem > 0) k = 1000;
                if (k > hb) hb = k;
            }
            Hs[j] = hb;
        }
        for (int a1 = 0; a1 < np; a1++) for (int b1 = a1 + 1; b1 < np; b1++)
            if (ORDER == 0 ? Hs[b1] > Hs[a1] : R[b1] < R[a1]) {
                int t; t = P[a1]; P[a1] = P[b1]; P[b1] = t; t = E[a1]; E[a1] = E[b1]; E[b1] = t;
                t = C[a1]; C[a1] = C[b1]; C[b1] = t; t = R[a1]; R[a1] = R[b1]; R[b1] = t; t = Hs[a1]; Hs[a1] = Hs[b1]; Hs[b1] = t;
            }
        int tv = 0; for (int j = 0; j < np; j++) tv += Hs[j];
        nodes = leaves = 0; found_any = 0;
        best = maxmode ? 0 : T;
        if (tv > best) search(0);
        line[strcspn(line, "\n")] = 0;
        if (maxmode) { printf("%s | M=%d tv=%d maxh=%d nodes=%lld leaves=%lld res", line, M, tv, best, nodes, leaves);
            for (int j = 0; j < np; j++) printf(" %d:%d:%d", P[j], found_any ? fail_res[j] : 0, R[j]); printf("\n"); }
        else if (!found_any) printf("%s | M=%d tv=%d OK nodes=%lld leaves=%lld\n", line, M, tv, nodes, leaves);
        else {
            printf("%s | M=%d tv=%d FAIL h=%d res", line, M, tv, best);
            for (int j = 0; j < np; j++) printf(" %d:%d mod %d", P[j], fail_res[j], R[j]);
            printf("\n");
        }
        fflush(stdout);
    }
    return 0;
}
