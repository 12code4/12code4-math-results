/* enum.c -- recheck3: brute-force counts on the hexagonal (triangular-lattice) cells.
 *   A(n): fixed polyhexes, Redelmeier's algorithm (root = lexicographically least cell).
 *   D(n): number of complete DFS derivations of the DFS encoding of the paper
 *         (root at origin; real tested-set semantics), which must equal n*A(n).
 * usage: ./enum NMAX
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define W 48
#define OFF 24
static const int DQ[6] = {1, 1, 0, -1, -1, 0};
static const int DR[6] = {0, -1, -1, 0, 1, 1};
static int NMAX;

/* ---------- Redelmeier ---------- */
static unsigned char seen[W][W];
static long long cntA[32];
static int untq[4096], untr[4096];

static int allowed(int q, int r) { /* cells lexicographically >= origin in (r,q) order */
    return r > 0 || (r == 0 && q >= 0);
}
static void redel(int nunt, int size) {
    while (nunt > 0) {
        nunt--;
        int q = untq[nunt], r = untr[nunt];
        cntA[size + 1]++;
        if (size + 1 < NMAX) {
            int add = 0;
            for (int d = 0; d < 6; d++) {
                int a = q + DQ[d], b = r + DR[d];
                if (allowed(a, b) && !seen[a + OFF][b + OFF]) {
                    seen[a + OFF][b + OFF] = 1;
                    untq[nunt + add] = a; untr[nunt + add] = b; add++;
                }
            }
            /* recursion on a copy of the untried stack: elements below nunt plus new ones */
            int base = nunt;
            static int saveq[64][4096], saver[64][4096];
            memcpy(saveq[size], untq, sizeof(int) * (base + add));
            memcpy(saver[size], untr, sizeof(int) * (base + add));
            redel(base + add, size + 1);
            memcpy(untq, saveq[size], sizeof(int) * (base + add));
            memcpy(untr, saver[size], sizeof(int) * (base + add));
            for (int i = 0; i < add; i++) seen[untq[base + i] + OFF][untr[base + i] + OFF] = 0;
        }
    }
}

/* ---------- DFS-encoding derivations ---------- */
static unsigned char tested[W][W];
typedef struct { int cq[6], cr[6], cd[6], k, pos; } Frame;
static Frame fr[64]; static int nf;
static int used, target; static long long cntD;

static void visit(int q, int r, int k);
static void advance(void) {
    /* frames are never popped here: exhausted frames are skipped (stack depth <= n) */
    int f = nf - 1;
    while (f >= 0 && fr[f].pos == fr[f].k) f--;
    if (f < 0) { if (used == target) cntD++; return; }
    int p = fr[f].pos++;
    visit(fr[f].cq[p], fr[f].cr[p], fr[f].cd[p]);
    fr[f].pos--;
}
static void visit(int q, int r, int k) {
    int ord[6], no = 0;
    if (k < 0) for (int d = 0; d < 6; d++) ord[no++] = d;
    else { int o[6] = {k + 5, k, k + 1, k + 2, k + 4, k + 3}; for (int i = 0; i < 6; i++) ord[no++] = o[i] % 6; }
    int uq[6], ur[6], ud[6], nu = 0;
    for (int i = 0; i < no; i++) {
        int d = ord[i], a = q + DQ[d], b = r + DR[d];
        if (!tested[a + OFF][b + OFF]) { uq[nu] = a; ur[nu] = b; ud[nu] = d; nu++; }
    }
    for (int i = 0; i < nu; i++) tested[uq[i] + OFF][ur[i] + OFF] = 1;
    for (int sub = 0; sub < (1 << nu); sub++) {
        int c = __builtin_popcount(sub);
        if (used + c > target) continue;
        Frame *F = &fr[nf]; F->k = 0; F->pos = 0;
        for (int i = 0; i < nu; i++) if ((sub >> i) & 1) { F->cq[F->k] = uq[i]; F->cr[F->k] = ur[i]; F->cd[F->k] = ud[i]; F->k++; }
        nf++; used += c;
        advance();
        used -= c; nf--;
    }
    for (int i = 0; i < nu; i++) tested[uq[i] + OFF][ur[i] + OFF] = 0;
}

int main(int argc, char **argv) {
    NMAX = argc > 1 ? atoi(argv[1]) : 10;
    memset(seen, 0, sizeof seen);
    seen[OFF][OFF] = 1; untq[0] = 0; untr[0] = 0;
    redel(1, 0);
    for (int n = 1; n <= NMAX; n++) {
        target = n; cntD = 0; used = 1; nf = 0;
        memset(tested, 0, sizeof tested);
        tested[OFF][OFF] = 1;
        visit(0, 0, -1);
        printf("n=%2d A=%lld D=%lld nA=%lld %s\n", n, cntA[n], cntD, n * cntA[n], cntD == n * cntA[n] ? "OK" : "MISMATCH");
        fflush(stdout);
    }
    return 0;
}
