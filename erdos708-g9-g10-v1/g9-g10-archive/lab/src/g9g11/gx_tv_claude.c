/* Erdős #708, g(9)-g(11) relay (2026-12-13).  Enumerate every n-set A subset GS(M; r) with
 * max A = M (input from gx_prep_claude.py), compute TV(A) = sum_p H_p(e_p(A)) (Theorem TV:
 * h(A, I) <= TV(A) on every window of length M), and print every A with TV(A) > T.
 * 2026-12-13: size checks added (referee2 P5); exits with an error instead of overflowing.
 * usage: gx_tv_claude n T < prep.txt > residue.txt   (stderr: per-M counts) */
#include <stdio.h>
#include <stdlib.h>
#define MAXG 64
#define MAXP 16
#define MAXE 128
static int n, T, M, k, G[MAXG], np, P[MAXP], Emax[MAXP], H[MAXP][MAXE], V[MAXG][MAXP];
static int sel[16], e[MAXP]; static long long cnt, res;
static void rec(int start, int depth) {
    if (depth == n - 1) {
        int tv = 0;
        for (int j = 0; j < np; j++) tv += H[j][e[j]];
        cnt++;
        if (tv > T) { res++; printf("R %d", M); for (int i = 0; i < n - 1; i++) printf(" %d", G[sel[i]]); printf(" %d tv=%d\n", M, tv); }
        return;
    }
    for (int i = start; i <= k - 1 - (n - 1 - depth); i++) {   /* indices 0..k-2 are < M */
        sel[depth] = i;
        for (int j = 0; j < np; j++) e[j] += V[i][j];
        rec(i + 1, depth + 1);
        for (int j = 0; j < np; j++) e[j] -= V[i][j];
    }
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); T = atoi(argv[2]); char tag[4]; long long tc = 0, tr = 0;
    while (scanf("%3s", tag) == 1) {
        scanf("%d %d", &M, &k);
        if (k > MAXG || n - 1 > 16 || n < 2) { fprintf(stderr, "size limit: k=%d n=%d\n", k, n); return 1; }
        for (int i = 0; i < k; i++) scanf("%d", &G[i]);
        scanf("%3s %d", tag, &np);
        if (np > MAXP) { fprintf(stderr, "size limit: np=%d\n", np); return 1; }
        for (int j = 0; j < np; j++) scanf("%d", &P[j]);
        for (int j = 0; j < np; j++) { scanf("%3s %d", tag, &Emax[j]);
            if (Emax[j] >= MAXE) { fprintf(stderr, "size limit: Emax=%d\n", Emax[j]); return 1; }
            for (int x = 0; x <= Emax[j]; x++) scanf("%d", &H[j][x]); }
        if (G[k - 1] != M) { fprintf(stderr, "bad input\n"); return 1; }
        for (int i = 0; i < k; i++) for (int j = 0; j < np; j++) { int d = G[i], v = 0; while (d % P[j] == 0) { d /= P[j]; v++; } V[i][j] = v; }
        for (int j = 0; j < np; j++) { int d = M, v = 0; while (d % P[j] == 0) { d /= P[j]; v++; } e[j] = v; }
        cnt = res = 0; rec(0, 0); tc += cnt; tr += res;
        fprintf(stderr, "M %d |GS|=%d sets %lld TV>%d %lld\n", M, k, cnt, T, res);
        fflush(stdout);
    }
    fprintf(stderr, "total sets %lld residue %lld\n", tc, tr);
    return 0;
}
