/* Referee-4 independent exact evaluator of (T w)(a) for the ice layer transfer matrix.
 * Written from the definition in the paper only.
 *
 * Layer = Cayley multigraph of Z_m x Z_k, site s = i + m*j (i in Z_m along a "row", j in Z_k).
 * State a in {0,1}^{mk}; T(a,b) = #orientations of the 2mk layer edges with in-degree 2 - a_s + b_s.
 * Row cycle j: edges {(i,j),(i+1,j)}, bit g_i = 1 means head at (i+1,j).
 * Column edge between (i,j) and (i,j+1): bit f_j[i] = 1 means head at (i,j+1).
 * Site (i,j): in-degree = rin_g(i) + f_{j-1}[i] + 1 - f_j[i]  =>  b = rin + fin - fout - 1 + a.
 *
 * Usage: rtw m k infile outfile
 *   infile : 2^{mk} unsigned 64-bit integers w(b) (full state space, little endian)
 *   outfile: 2^{mk} unsigned __int128 values (Tw)(a), little endian (lo, hi)
 * Exact: all arithmetic in unsigned __int128; caller guarantees 2mk + bits(max w) <= 127.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;

int m, k, n;
/* for each (fin, b) a list of (a, fout, cnt) */
typedef struct { int a, fout; unsigned cnt; } ent;
ent *lst[1 << 8][1 << 8]; int lcnt[1 << 8][1 << 8];

static void build_tables(void) {
    int M = 1 << m;
    for (int fin = 0; fin < M; fin++)
        for (int b = 0; b < M; b++) {
            unsigned acc[1 << 8][1 << 8];
            memset(acc, 0, sizeof acc);
            for (int g = 0; g < M; g++)
                for (int fout = 0; fout < M; fout++) {
                    int a = 0, ok = 1;
                    for (int i = 0; i < m && ok; i++) {
                        int gi = (g >> i) & 1, gp = (g >> ((i - 1 + m) % m)) & 1;
                        int rin = gp + (1 - gi);
                        int bi = (b >> i) & 1, fi = (fin >> i) & 1, fo = (fout >> i) & 1;
                        int ai = bi - rin - fi + fo + 1;
                        if (ai < 0 || ai > 1) ok = 0; else a |= ai << i;
                    }
                    if (ok) acc[a][fout]++;
                }
            int c = 0;
            for (int a = 0; a < M; a++) for (int fo = 0; fo < M; fo++) if (acc[a][fo]) c++;
            lst[fin][b] = malloc(sizeof(ent) * (c + 1)); lcnt[fin][b] = c; c = 0;
            for (int a = 0; a < M; a++) for (int fo = 0; fo < M; fo++)
                if (acc[a][fo]) { lst[fin][b][c].a = a; lst[fin][b][c].fout = fo; lst[fin][b][c].cnt = acc[a][fo]; c++; }
        }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    m = atoi(argv[1]); k = atoi(argv[2]); n = m * k;
    if (m > 8 || n > 24) { fprintf(stderr, "too big\n"); return 1; }
    size_t S = (size_t)1 << n; int M = 1 << m;
    uint64_t *w = malloc(S * 8);
    FILE *fi = fopen(argv[3], "rb"); if (fread(w, 8, S, fi) != S) { fprintf(stderr, "read\n"); return 1; } fclose(fi);
    build_tables();
    u128 *Y = calloc((size_t)M * S, sizeof(u128)), *Z = calloc((size_t)M * S, sizeof(u128));
    u128 *res = calloc(S, sizeof(u128));
    size_t R = S >> m; /* number of "rest" values */
    for (int wrap = 0; wrap < M; wrap++) {
        memset(Y, 0, (size_t)M * S * sizeof(u128));
        for (size_t x = 0; x < S; x++) Y[(size_t)wrap * S + x] = w[x];
        for (int j = 0; j < k; j++) {
            memset(Z, 0, (size_t)M * S * sizeof(u128));
            int sh = m * j; size_t lowmask = ((size_t)1 << sh) - 1;
            #pragma omp parallel for schedule(dynamic, 1024)
            for (size_t r = 0; r < R; r++) {
                size_t base = (r & lowmask) | ((r >> sh) << (sh + m)); /* rest bits with slice j zero */
                for (int fin = 0; fin < M; fin++) {
                    u128 *Yf = Y + (size_t)fin * S;
                    for (int b = 0; b < M; b++) {
                        u128 y = Yf[base | ((size_t)b << sh)];
                        if (!y) continue;
                        ent *e = lst[fin][b]; int c = lcnt[fin][b];
                        for (int t = 0; t < c; t++)
                            Z[(size_t)e[t].fout * S + (base | ((size_t)e[t].a << sh))] += (u128)e[t].cnt * y;
                    }
                }
            }
            u128 *tmp = Y; Y = Z; Z = tmp;
        }
        for (size_t x = 0; x < S; x++) res[x] += Y[(size_t)wrap * S + x];
        fprintf(stderr, "wrap %d done\n", wrap);
    }
    FILE *fo = fopen(argv[4], "wb"); fwrite(res, sizeof(u128), S, fo); fclose(fo);
    return 0;
}
