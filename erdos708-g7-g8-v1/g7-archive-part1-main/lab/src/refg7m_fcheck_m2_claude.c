/* refg7m_fcheck_m2_claude.c -- referee R29 (Entry 161), machine 2. Own code.
 * (1) Reads the distinct fine vectors written by refg7m_enum_m2_claude (raw int8 records of R = 9 bytes:
 *     exponents at 2,3,5,7,11,13,17,19 and k_23 = number of prime factors >= 23 with multiplicity),
 *     computes their exact Pareto maxima (sort by coordinate sum, descending; keep x iff no kept y >= x),
 *     and writes the maxima as text "f_1 .. f_9" to argv[3].
 * (2) Checks every maximum DIRECTLY against stage-2 OK lines (file argv[2], lines "M0 T e2 e3 e5 e7 e11
 *     e13 e17 e19", already restricted by the caller to M0 <= M): x is certified at level P0 in {11,17,23}
 *     iff its projection (core = exponents at primes < P0, kappa = k_23 + exponents at P0 <= p < 23)
 *     satisfies: core empty and kappa <= 9, or some line has core <= K-core pointwise and T + kappa <= 9.
 *     Since projection is monotone and certification is down-closed, checking the maxima covers every vector.
 * usage: refg7m_fcheck_m2_claude VECS.bin KLINES.txt MAXIMA_OUT.txt
 * Build: gcc -O2 -o refg7m_fcheck_m2_claude refg7m_fcheck_m2_claude.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define R 9
typedef struct { int8_t c[R]; int s; } vec;
static int cmps(const void *a, const void *b) { return ((const vec *)b)->s - ((const vec *)a)->s; }

int main(int argc, char **argv) {
    if (argc < 4) return 1;
    FILE *f = fopen(argv[1], "rb");
    fseek(f, 0, SEEK_END); long n = ftell(f) / R; fseek(f, 0, SEEK_SET);
    vec *v = malloc(n * sizeof(vec));
    for (long i = 0; i < n; i++) {
        if (fread(v[i].c, 1, R, f) != R) return 2;
        v[i].s = 0; for (int j = 0; j < R; j++) v[i].s += v[i].c[j];
    }
    fclose(f);
    qsort(v, n, sizeof(vec), cmps);
    /* Pareto maxima; a dominated x has sum <= its dominator's, equal sums imply equality (all distinct) */
    vec *fr = malloc(n * sizeof(vec)); long nf = 0;
    for (long i = 0; i < n; i++) {
        int dom = 0;
        for (long k = 0; k < nf && !dom; k++) {
            if (fr[k].s <= v[i].s) continue;   /* a strict dominator has strictly larger sum */
            int ge = 1;
            for (int j = 0; j < R; j++) if (fr[k].c[j] < v[i].c[j]) { ge = 0; break; }
            if (ge) {                           /* move to front: cheap heuristic, exactness unaffected */
                vec t = fr[k]; memmove(fr + 1, fr, k * sizeof(vec)); fr[0] = t; dom = 1;
            }
        }
        if (!dom) fr[nf++] = v[i];
    }
    FILE *o = fopen(argv[3], "w");
    for (long k = 0; k < nf; k++) {
        for (int j = 0; j < R; j++) fprintf(o, j ? " %d" : "%d", fr[k].c[j]);
        fputc('\n', o);
    }
    fclose(o);
    /* K lines */
    FILE *kf = fopen(argv[2], "r");
    int cap = 1 << 16, nk = 0; int (*K)[R] = malloc(cap * sizeof *K);
    int M0, T, e[8];
    while (fscanf(kf, "%d %d %d %d %d %d %d %d %d %d", &M0, &T, e, e + 1, e + 2, e + 3, e + 4, e + 5, e + 6, e + 7) == 10) {
        if (T > 9) continue;
        if (nk == cap) { cap *= 2; K = realloc(K, cap * sizeof *K); }
        K[nk][0] = T; for (int j = 0; j < 8; j++) K[nk][j + 1] = e[j];
        nk++;
    }
    fclose(kf);
    const int lev[3] = {11, 17, 23};
    const int pr[8] = {2, 3, 5, 7, 11, 13, 17, 19};
    long bylev[3] = {0, 0, 0}, unc = 0, empty = 0;
    for (long k = 0; k < nf; k++) {
        int ok = 0;
        for (int L = 0; L < 3 && !ok; L++) {
            int core[8], kap = fr[k].c[8], nz = 0;
            for (int j = 0; j < 8; j++) {
                if (pr[j] < lev[L]) { core[j] = fr[k].c[j]; nz |= core[j]; }
                else { core[j] = 0; kap += fr[k].c[j]; }
            }
            if (!nz) { if (kap <= 9) { ok = 1; empty++; bylev[L]++; } continue; }
            for (int i = 0; i < nk && !ok; i++) {
                if (K[i][0] + kap > 9) continue;
                int le = 1;
                for (int j = 0; j < 8; j++) if (core[j] > K[i][j + 1]) { le = 0; break; }
                if (le) { ok = 1; bylev[L]++; }
            }
        }
        if (!ok) {
            unc++;
            printf("UNCOVERED");
            for (int j = 0; j < R; j++) printf(" %d", fr[k].c[j]);
            printf("\n");
        }
    }
    printf("distinct %ld maxima %ld klines %d cert_11 %ld cert_17 %ld cert_23 %ld (empty-core %ld) uncovered %ld\n",
           n, nf, nk, bylev[0], bylev[1], bylev[2], empty, unc);
    return 0;
}
