/* sim.c -- recheck3: direct simulation of the grammar, derivation by derivation,
 * in absolute (translated, never rotated) frames; no type table, no variables.
 *
 * mode G: count grammar derivations with n nodes (children = any subset of the
 *         neighbours not in the known set K) -> must reproduce the series of the
 *         variable system built by build.c.
 * mode R: run the REAL DFS encoding (children = subsets of the truly untested
 *         neighbours, global tested grid) while carrying the grammar's known
 *         sets K alongside, and assert at every node that K is a subset of the
 *         real tested set (hence real choices are grammar-legal).  Counts n*A(n).
 * usage: ./sim G|R NMAX
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const int DQ[6] = {1, 1, 0, -1, -1, 0};
static const int DR[6] = {0, -1, -1, 0, 1, 1};
static int cq[19], cr[19], ncell, ORIG, NBI[6];
static int TR[6][19];       /* cell p (frame of v) -> p - D[d] (frame of child d), or -1 */
static int BK[6][19];       /* cell p (frame of child d) -> p + D[d] (frame of v), or -1 */
static unsigned BALLAT[6];  /* in frame of child d: cells within dist 2 of the parent (-D[d]) */

static int hd(int q, int r) { int s = -q - r; q = abs(q); r = abs(r); s = abs(s); return q > r ? (q > s ? q : s) : (r > s ? r : s); }
static int ix(int q, int r) { for (int i = 0; i < ncell; i++) if (cq[i] == q && cr[i] == r) return i; return -1; }
static unsigned mp(unsigned m, const int *t) { unsigned o = 0; while (m) { int i = __builtin_ctz(m); m &= m - 1; if (t[i] >= 0) o |= 1u << t[i]; } return o; }

#define OFF 32
#define W 64
static unsigned char tested[W][W];
static char mode; static int target, used; static long long cnt, checks;

typedef struct Rec {
    int q, r, k;            /* absolute position, incoming direction (-1 root) */
    unsigned K;             /* known set in v's (translated) frame */
    int kids[6], nk, i;     /* chosen children directions, next index */
    const struct Rec *par;
} Rec;

static void run_node(int q, int r, int k, unsigned K, const Rec *par);

static void proceed(Rec rec) {   /* rec passed by value: backtracking is automatic */
    if (rec.i == rec.nk) {
        if (!rec.par) { if (used == target) cnt++; return; }
        Rec p = *rec.par;
        unsigned ex = rec.K & BALLAT[rec.k];          /* exit, in v's frame */
        p.K |= mp(ex, BK[rec.k]);                      /* merged into parent's frame */
        p.i++;
        proceed(p);
        return;
    }
    int d = rec.kids[rec.i];
    run_node(rec.q + DQ[d], rec.r + DR[d], d, mp(rec.K, TR[d]), &rec);
}

static void run_node(int q, int r, int k, unsigned K, const Rec *par) {
    int ord[6], no = 0;
    if (k < 0) for (int d = 0; d < 6; d++) ord[no++] = d;
    else { int o[6] = {k + 5, k, k + 1, k + 2, k + 4, k + 3}; for (int i = 0; i < 6; i++) ord[no++] = o[i] % 6; }
    int cand[6], nc = 0;
    if (mode == 'R') {
        /* soundness check: every known cell is really tested */
        for (int i = 0; i < ncell; i++) if ((K >> i) & 1u) {
            checks++;
            if (!tested[q + cq[i] + OFF][r + cr[i] + OFF]) { fprintf(stderr, "UNSOUND at node (%d,%d)\n", q, r); exit(2); }
        }
        for (int j = 0; j < no; j++) {
            int d = ord[j];
            if (!tested[q + DQ[d] + OFF][r + DR[d] + OFF]) {
                if ((K >> NBI[d]) & 1u) { fprintf(stderr, "real child not grammar-allowed\n"); exit(2); }
                cand[nc++] = d;
            }
        }
        for (int j = 0; j < nc; j++) tested[q + DQ[cand[j]] + OFF][r + DR[cand[j]] + OFF] = 1;
    } else {
        for (int j = 0; j < no; j++) if (!((K >> NBI[ord[j]]) & 1u)) cand[nc++] = ord[j];
    }
    unsigned Kv = K; for (int d = 0; d < 6; d++) Kv |= 1u << NBI[d];
    for (int sub = 0; sub < (1 << nc); sub++) {
        int c = __builtin_popcount(sub);
        if (used + c > target) continue;
        Rec rec; rec.q = q; rec.r = r; rec.k = k; rec.K = Kv; rec.nk = 0; rec.i = 0; rec.par = par;
        for (int j = 0; j < nc; j++) if ((sub >> j) & 1) rec.kids[rec.nk++] = cand[j];
        used += c;
        proceed(rec);
        used -= c;
    }
    if (mode == 'R') for (int j = 0; j < nc; j++) tested[q + DQ[cand[j]] + OFF][r + DR[cand[j]] + OFF] = 0;
}

int main(int argc, char **argv) {
    mode = argv[1][0]; int NMAX = atoi(argv[2]);
    for (int q = -2; q <= 2; q++) for (int r = -2; r <= 2; r++) if (hd(q, r) <= 2) { cq[ncell] = q; cr[ncell] = r; ncell++; }
    ORIG = ix(0, 0);
    for (int d = 0; d < 6; d++) {
        NBI[d] = ix(DQ[d], DR[d]); BALLAT[d] = 0;
        for (int i = 0; i < ncell; i++) {
            TR[d][i] = ix(cq[i] - DQ[d], cr[i] - DR[d]);
            BK[d][i] = ix(cq[i] + DQ[d], cr[i] + DR[d]);
            if (hd(cq[i] + DQ[d], cr[i] + DR[d]) <= 2) BALLAT[d] |= 1u << i;
        }
    }
    for (int n = 1; n <= NMAX; n++) {
        target = n; used = 1; cnt = 0;
        memset(tested, 0, sizeof tested); tested[OFF][OFF] = 1;
        run_node(0, 0, -1, 1u << ORIG, NULL);
        printf("%c n=%2d count=%lld\n", mode, n, cnt); fflush(stdout);
    }
    if (mode == 'R') printf("soundness checks passed: %lld cell-membership checks\n", checks);
    return 0;
}
