/* g9mid_satk_claude.c -- Erdos #708, leaf filter by maximal-sum swaps (Lemma SATk), 2026-12-13, Claude.
 * Proof: results/g9-g11/mid-search/NOTES.txt, Lemma SATk.
 *
 * Input: leaf lines "L M a_1 .. a_n" (stdin, increasing, a_n = M).  For each leaf B look for a SWAP:
 * S subset B \ {M} nonempty and S' = |S| distinct integers in [2, M-1] \ B with prod S | prod S' and
 * sum S' > sum S.  Then B' = (B \ S) u S' has M in B', prod B | prod B' and sum B' > sum B, so B is
 * not of maximal element sum in F(B) and need not be checked (Lemma SATk).  Conversely every B' in
 * F(B) with larger sum is such a swap (S = B \ B', S' = B' \ B), so a search over all S is the exact
 * maximal-sum test.  The search for S' is a DFS d_1 > d_2 > .. > d_k with the residual
 * prod S / gcd(prod S, d_1 .. d_j) and the bound "the remaining sum can still exceed sum S"; the
 * last element is the largest multiple of the residual below d_{k-1} outside B.  A node budget per S
 * (option) only makes the test weaker (a leaf is killed only with an explicit witness).
 * Output: "K M a_1 .. a_n | s_1 .. s_k -> t_1 .. t_k" (killed, with witness), or the leaf line unchanged
 * followed by " # satk-open N" when some S hit the budget (N = number of such S), else unchanged.
 * usage: g9mid_satk_claude [KMAX (default 8)] [BUDGET per S (default 2e7)] < leaves > out
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXM 2000
static int inB[MAXM + 1], M, k, sumS, w[16], found;
static long long budget, used;
typedef unsigned __int128 u128;   /* prod S <= 560^8 < 2^74: needs 128 bits */
static u128 gcdq(u128 a, u128 b) { while (b) { u128 t = a % b; a = b; b = t; } return a; }

/* place d_j (j = 0-based), all < lim; residual r; acc = sum so far */
static void dfs(int j, int lim, u128 r, int acc) {
    if (found || used > budget) return;
    used++;
    int left = k - j;                       /* elements still to place, each < lim, distinct */
    /* max possible remaining sum: (lim-1) + (lim-2) + .. + (lim-left) */
    long long mx = (long long)left * lim - (long long)left * (left + 1) / 2;
    if (acc + mx <= sumS) return;
    if (left == 1) {
        if (r > (u128)(lim - 1)) return;
        long long rr = (long long)r;
        for (long long d = ((lim - 1) / rr) * rr; d >= 2 && acc + d > sumS; d -= rr)
            if (!inB[d]) { w[j] = (int)d; found = 1; return; }
        return;
    }
    for (int d = lim - 1; d >= 2; d--) {
        if (inB[d]) continue;
        long long mx2 = d + (long long)(left - 1) * d - (long long)(left - 1) * left / 2;   /* d + (d-1) + .. */
        if (acc + mx2 <= sumS) break;
        u128 r2 = r / gcdq(r, (u128)d);
        w[j] = d;
        dfs(j + 1, d, r2, acc + d);
        if (found || used > budget) return;
    }
}

int main(int argc, char **argv) {
    int KMAX = argc > 1 ? atoi(argv[1]) : 8;
    budget = argc > 2 ? (long long)atof(argv[2]) : 20000000LL;
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        if (line[0] != 'L') { fputs(line, stdout); continue; }
        int B[32], nb = 0; char *p = line + 1;
        M = (int)strtol(p, &p, 10);
        while (1) { char *q; long v = strtol(p, &q, 10); if (q == p) break; B[nb++] = (int)v; p = q; }
        if (M > MAXM || nb < 2 || B[nb - 1] != M) { fprintf(stderr, "bad line\n"); return 1; }
        memset(inB, 0, sizeof inB); for (int i = 0; i < nb; i++) inB[B[i]] = 1;
        int m = nb - 1, open = 0, ks = 0, s[16], wit[16];
        found = 0;
        for (k = 1; k <= KMAX && k <= m && !found; k++)
            for (int mask = 1; mask < (1 << m) && !found; mask++) {
                if (__builtin_popcount(mask) != k) continue;
                u128 P = 1; sumS = 0;
                for (int i = 0; i < m; i++) if (mask >> i & 1) { P *= B[i]; sumS += B[i]; }
                used = 0;
                dfs(0, M, P, 0);
                if (found) { ks = 0; for (int i = 0; i < m; i++) if (mask >> i & 1) s[ks++] = B[i]; for (int t = 0; t < k; t++) wit[t] = w[t]; }
                else if (used > budget) open++;
            }
        if (found) {
            printf("K %d", M); for (int i = 0; i < nb; i++) printf(" %d", B[i]);
            printf(" |"); for (int t = 0; t < ks; t++) printf(" %d", s[t]);
            printf(" ->"); for (int t = 0; t < ks; t++) printf(" %d", wit[t]); printf("\n");
        } else {
            line[strcspn(line, "\n")] = 0;
            if (open) printf("%s # satk-open %d\n", line, open); else printf("%s\n", line);
        }
        fflush(stdout);
    }
    return 0;
}
