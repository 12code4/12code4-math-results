/* enum_saw.c -- brute-force count of n-step self-avoiding walks c_n, from the definition.
 * (ledger checker, saw-upper, 2026-11-26; independent of problems/saw-connective/src)
 *
 * Lattices:  zd D   (Z^D, steps +-e_i)
 *            tri    (triangular lattice in cube coordinates x+y+z=0, the 6 vectors
 *                    (1,-1,0),(1,0,-1),(0,1,-1),(-1,1,0),(-1,0,1),(0,-1,1))
 * The walk is kept as an explicit list of visited points; a step is allowed iff the
 * new point differs from every visited point (linear scan).  The first step is fixed
 * to direction 0 and the count multiplied by the number of directions (all directions
 * are equivalent under a lattice automorphism fixing the origin).
 * Usage: enum_saw zd D NMAX | enum_saw tri NMAX     prints c_1 .. c_NMAX
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int DIM, ND, NMAX;
static int DIR[32][12];
static int P[64][12];          /* visited points P[0..len] */
static unsigned long long CNT[64];

static void dfs(int len) {
    CNT[len]++;
    if (len == NMAX) return;
    for (int c = 0; c < ND; c++) {
        int q[12];
        for (int i = 0; i < DIM; i++) q[i] = P[len][i] + DIR[c][i];
        int hit = 0;
        for (int j = 0; j <= len && !hit; j++) {
            int eq = 1;
            for (int i = 0; i < DIM; i++) if (P[j][i] != q[i]) { eq = 0; break; }
            hit = eq;
        }
        if (hit) continue;
        memcpy(P[len + 1], q, sizeof q);
        dfs(len + 1);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
    if (!strcmp(argv[1], "tri")) {
        int v[6][3] = {{1,-1,0},{1,0,-1},{0,1,-1},{-1,1,0},{-1,0,1},{0,-1,1}};
        DIM = 3; ND = 6; NMAX = atoi(argv[2]);
        for (int c = 0; c < 6; c++) for (int i = 0; i < 3; i++) DIR[c][i] = v[c][i];
    } else {
        DIM = atoi(argv[2]); NMAX = atoi(argv[3]); ND = 2 * DIM;
        for (int c = 0; c < ND; c++) { for (int i = 0; i < DIM; i++) DIR[c][i] = 0; DIR[c][c / 2] = (c % 2) ? -1 : 1; }
    }
    memset(P, 0, sizeof P);
    for (int i = 0; i < DIM; i++) P[1][i] = DIR[0][i];
    dfs(1);
    printf("%s%s c_n:", argv[1], argc > 3 ? argv[2] : "");
    for (int n = 1; n <= NMAX; n++) printf(" %llu", CNT[n] * (unsigned long long)ND);
    printf("\n");
    return 0;
}
