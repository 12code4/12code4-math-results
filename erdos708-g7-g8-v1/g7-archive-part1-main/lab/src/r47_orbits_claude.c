/* r47_orbits_claude.c -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.
 *
 * Independent count of the Gamma_2 types of Entries 193/196 by the orbit-counting (Burnside / Cauchy-Frobenius)
 * identity, with no canonical form at all (so it shares neither code nor method with largeM_types_claude.py's
 * canon() or with r45_types_claude.c's "minimal permuted mask"):
 *
 *   #orbits of valid 7-sets on k labels  =  (1/k!) * sum over valid labelled 7-sets X of |Stab_{S_k}(X)|.
 *
 * Universe U_k = {slots (i <= j) on k labels} x {cofactor s = 1..6}; X is valid iff |X| = 7 and every label lies in
 * at least 3 elements of X (an element on slot (i, i) counts once for i).  Counts are split by c = #{s >= 2}.
 * The enumeration of 7-subsets is a plain recursion with a degree-feasibility cut (remaining items cannot raise a
 * label to 3), which is exact.
 *
 * usage: r47_orbits_claude
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>

static int K, NSLOT, NU;
static int si[10], sj[10];
static int uslot[60], ucof[60];
static int perm[24][4], NP;
static int pimg[24][60];
static long long stabsum[5][8], labelled[5][8];
static int ch[7];
static int deg[4];
/* suffix capacity: how many items with index >= u touch label v */
static int suff[61][4];

static void perms(void) {
    int a[4];
    NP = 0;
    for (a[0] = 0; a[0] < K; a[0]++)
        for (a[1] = 0; a[1] < (K > 1 ? K : 1); a[1]++)
            for (a[2] = 0; a[2] < (K > 2 ? K : 1); a[2]++)
                for (a[3] = 0; a[3] < (K > 3 ? K : 1); a[3]++) {
                    int ok = 1;
                    for (int x = 0; x < K; x++)
                        for (int y = x + 1; y < K; y++)
                            if (a[x] == a[y]) ok = 0;
                    if (!ok) continue;
                    for (int x = 0; x < 4; x++) perm[NP][x] = a[x];
                    NP++;
                }
}

static int slot_index(int i, int j) {
    if (i > j) { int t = i; i = j; j = t; }
    for (int t = 0; t < NSLOT; t++)
        if (si[t] == i && sj[t] == j) return t;
    return -1;
}

static void setup(int k) {
    K = k;
    NSLOT = 0;
    for (int i = 0; i < K; i++)
        for (int j = i; j < K; j++) { si[NSLOT] = i; sj[NSLOT] = j; NSLOT++; }
    NU = NSLOT * 6;
    for (int u = 0; u < NU; u++) { uslot[u] = u / 6; ucof[u] = u % 6 + 1; }
    perms();
    for (int g = 0; g < NP; g++)
        for (int u = 0; u < NU; u++) {
            int t = slot_index(perm[g][si[uslot[u]]], perm[g][sj[uslot[u]]]);
            pimg[g][u] = t * 6 + (ucof[u] - 1);
        }
    for (int v = 0; v < 4; v++) suff[NU][v] = 0;
    for (int u = NU - 1; u >= 0; u--)
        for (int v = 0; v < 4; v++)
            suff[u][v] = suff[u + 1][v] + ((v < K && (si[uslot[u]] == v || sj[uslot[u]] == v)) ? 1 : 0);
}

static void leaf(void) {
    for (int v = 0; v < K; v++)
        if (deg[v] < 3) return;
    uint64_t m = 0;
    int c = 0;
    for (int t = 0; t < 7; t++) { m |= 1ULL << ch[t]; if (ucof[ch[t]] >= 2) c++; }
    int st = 0;
    for (int g = 0; g < NP; g++) {
        uint64_t m2 = 0;
        for (int t = 0; t < 7; t++) m2 |= 1ULL << pimg[g][ch[t]];
        if (m2 == m) st++;
    }
    stabsum[K][c] += st;
    labelled[K][c]++;
}

static void rec(int start, int n) {
    if (n == 7) { leaf(); return; }
    /* cut: each label needs 3 - deg more touches, available among items >= start, and only 7 - n picks left */
    for (int v = 0; v < K; v++) {
        int need = 3 - deg[v];
        if (need > 0 && (suff[start][v] < need || need > 7 - n)) return;
    }
    if (NU - start < 7 - n) return;
    for (int u = start; u < NU; u++) {
        int a = si[uslot[u]], b = sj[uslot[u]];
        ch[n] = u;
        deg[a]++;
        if (b != a) deg[b]++;
        rec(u + 1, n + 1);
        deg[a]--;
        if (b != a) deg[b]--;
    }
}

int main(void) {
    long long fact[5] = {1, 1, 2, 6, 24};
    long long tot[8] = {0};
    for (int k = 1; k <= 4; k++) {
        setup(k);
        for (int v = 0; v < 4; v++) deg[v] = 0;
        rec(0, 0);
        for (int c = 0; c <= 7; c++) {
            if (stabsum[k][c] % fact[k]) {
                printf("ERROR: k %d c %d stabsum %lld not divisible by %lld\n", k, c, stabsum[k][c], fact[k]);
                return 1;
            }
            long long orb = stabsum[k][c] / fact[k];
            tot[c] += orb;
            printf("k %d c %d labelled %lld orbits %lld\n", k, c, labelled[k][c], orb);
        }
    }
    long long all = 0;
    for (int c = 0; c <= 7; c++) { printf("TOTAL c %d orbits %lld\n", c, tot[c]); all += tot[c]; }
    printf("TOTAL all %lld\n", all);
    return 0;
}
