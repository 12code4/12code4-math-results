/* Referee (g12): own enumerator for GX(n, r, T) from my_prep (ref_gs.py output).
   For each M: all n-sets A subset GS(M) with max A = M; e = v(prod A); TV = sum_p H_p(e_p).
   Residue: TV > T.  Keeps, per distinct e, the least M (and one set).  Then computes the set of
   maximal pairs (M,e) under (M' <= M and e' >= e) by brute pairwise comparison.
   usage: ref_enum n T prep counts.out rep.out anti.out */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define NP 6
static const int PR[NP] = {2,3,5,7,11,13};
static int n, T, L, k, G[64], V[64][NP], Hs[NP][256], Hlen[NP];
static int sel[32];
static long long cnt, res;
#define HS (1<<21)
typedef struct { uint64_t key; int M; short set[16]; int used; } Ent;
static Ent *tab;
static uint64_t pack(const int *e) { uint64_t x = 0; for (int j = 0; j < NP; j++) { if (e[j] > 255) { fprintf(stderr,"e too big\n"); exit(3);} x = x << 8 | (uint64_t)e[j]; } return x; }
static long nent = 0;
static void insert(const int *e) {
    uint64_t key = pack(e);
    uint64_t h = (key * 0x9E3779B97F4A7C15ULL) >> 43;
    while (tab[h].used && tab[h].key != key) h = (h + 1) & (HS - 1);
    if (!tab[h].used) { tab[h].used = 1; tab[h].key = key; tab[h].M = L; for (int i = 0; i < n - 1; i++) tab[h].set[i] = (short)G[sel[i]]; tab[h].set[n-1] = (short)L; nent++; if (nent > HS/2) { fprintf(stderr,"hash full\n"); exit(4);} }
    else if (L < tab[h].M) { fprintf(stderr, "M not increasing?\n"); exit(5); }
}
static int e[NP];
static void rec(int start, int depth) {
    if (depth == n - 1) {
        int tv = 0;
        for (int j = 0; j < NP; j++) { if (e[j] >= Hlen[j]) { fprintf(stderr, "H table short L=%d p=%d e=%d\n", L, PR[j], e[j]); exit(6);} tv += Hs[j][e[j]]; }
        cnt++;
        if (tv > T) { res++; insert(e); }
        return;
    }
    int remaining = n - 1 - depth;
    for (int i = start; i + remaining <= k - 1; i++) {
        sel[depth] = i;
        for (int j = 0; j < NP; j++) e[j] += V[i][j];
        rec(i + 1, depth + 1);
        for (int j = 0; j < NP; j++) e[j] -= V[i][j];
    }
}
typedef struct { int M; int e[NP]; int s; short set[16]; } Pair;
static int cmpPair(const void *a, const void *b) { const Pair *x = a, *y = b; if (x->s != y->s) return y->s - x->s; return x->M - y->M; }
int main(int argc, char **argv) {
    n = atoi(argv[1]); T = atoi(argv[2]);
    FILE *f = fopen(argv[3], "r"), *fc = fopen(argv[4], "w"), *fr = fopen(argv[5], "w"), *fa = fopen(argv[6], "w");
    tab = calloc(HS, sizeof(Ent));
    char line[65536]; long long tc = 0, tr = 0;
    int have = 0;
    for (;;) {
        char *got = fgets(line, sizeof line, f);
        if ((!got || line[0] == 'G') && have) {
            cnt = res = 0;
            for (int i = 0; i < k; i++) for (int j = 0; j < NP; j++) { int d = G[i], v = 0; while (d % PR[j] == 0) { d /= PR[j]; v++; } V[i][j] = v; }
            for (int j = 0; j < NP; j++) e[j] = V[k-1][j];
            rec(0, 0);
            fprintf(fc, "M %d |GS|=%d sets %lld TV>%d %lld\n", L, k, cnt, T, res);
            tc += cnt; tr += res; have = 0;
        }
        if (!got) break;
        if (line[0] == 'G') {
            char *s = line + 2; int off; sscanf(s, "%d %d%n", &L, &k, &off); s += off;
            if (k > 64) { fprintf(stderr, "k\n"); return 1; }
            for (int i = 0; i < k; i++) { sscanf(s, "%d%n", &G[i], &off); s += off; }
            if (G[k-1] != L) { fprintf(stderr, "max != L\n"); return 1; }
            for (int j = 0; j < NP; j++) { Hlen[j] = 1; Hs[j][0] = 0; }
            have = 1;
        } else if (line[0] == 'T') {
            char *s = line + 2; int off, p; sscanf(s, "%d%n", &p, &off); s += off;
            int j = 0; while (j < NP && PR[j] != p) j++;
            if (j == NP) { fprintf(stderr, "prime %d not in list\n", p); return 1; }
            int x, c = 0; while (sscanf(s, "%d%n", &x, &off) == 1) { Hs[j][c++] = x; s += off; }
            Hlen[j] = c;
        }
    }
    fprintf(fc, "total sets %lld residue %lld distinct e %ld\n", tc, tr, nent);
    /* reps */
    Pair *P = malloc(sizeof(Pair) * nent); long np = 0;
    for (long h = 0; h < HS; h++) if (tab[h].used) {
        Pair *q = &P[np++]; q->M = tab[h].M; q->s = 0; uint64_t x = tab[h].key;
        for (int j = NP - 1; j >= 0; j--) { q->e[j] = (int)(x & 255); x >>= 8; q->s += q->e[j]; }
        memcpy(q->set, tab[h].set, sizeof q->set);
    }
    for (long i = 0; i < np; i++) { fprintf(fr, "%d", P[i].M); for (int j = 0; j < NP; j++) fprintf(fr, " %d", P[i].e[j]); fprintf(fr, "\n"); }
    /* maximal elements: x is non-maximal iff some y != x has M_y <= M_x and e_y >= e_x */
    qsort(P, np, sizeof(Pair), cmpPair);
    long na = 0;
    for (long i = 0; i < np; i++) {
        int dom = 0;
        for (long j = 0; j < np && !dom; j++) {
            if (j == i) continue;
            if (P[j].s < P[i].s) break;   /* sorted by s desc: y must have s_y >= s_x */
            if (P[j].M > P[i].M) continue;
            int ge = 1; for (int t = 0; t < NP; t++) if (P[j].e[t] < P[i].e[t]) { ge = 0; break; }
            if (ge) dom = 1;   /* equal e impossible (distinct keys) so y != x as pair */
        }
        if (!dom) { na++; fprintf(fa, "%d", P[i].M); for (int t = 0; t < NP; t++) fprintf(fa, " %d", P[i].e[t]); fprintf(fa, " |"); for (int t = 0; t < n; t++) fprintf(fa, " %d", P[i].set[t]); fprintf(fa, "\n"); }
    }
    fprintf(fc, "antichain %ld\n", na);
    return 0;
}
