/* stream_verify.c -- lean, independent verifier of a stored Collatz-Wielandt certificate for the
 * PT memory automaton with contraction choices ("policy 3") on Z^d.
 * Written 2026-12-08 (overnight SAW lead, Claude) from the written specification (JOURNAL Entries 2, 4,
 * Lemma U); no code is shared with pt_auto.c, auto_c.c or auto_lean.c.
 *
 * What it proves, given the stored vector x (one uint64 per state, in discovery order) and a claim P/Q:
 *   For every state s of the automaton A built here, x_s >= 1 and
 *        Q * sum_{allowed directions c} min_{mode m} x[child_m(s,c)]  <=  P * x_s .
 *   The matrix M with one chosen child per (s,c) (the min-x child) is then a valid Lemma U automaton
 *   (every child forgets only visited vertices; checked below for every child, not assumed), the state
 *   set is closed and contains the root, so mu(Z^d) <= rho(M) <= P/Q (Collatz-Wielandt).
 *   The choice rule is ours (min x); it needs neither the producer's choice bits nor its policy.
 *   Additionally, if a choice file is given, the producer's merged transition list and chosen modes are
 *   reproduced and the same inequality is checked with the producer's choices (consistency only).
 * Mismatch of state numbering cannot produce a false pass: x is attached to OUR states by OUR order,
 * and every row is checked.
 *
 * Specification implemented (own words):
 *   state = a word of steps (codes 2a+s: axis a, s=0 '+', s=1 '-'), the remembered recent path ending at
 *           the walker; root = empty word.
 *   step c allowed  iff  the neighbour e_c of the endpoint is not a vertex of the word other than the end.
 *   child, mode m in {0,1,2}: append c; while (length + |sum of steps|_1 > K): if m>0 and some U-turn
 *           (t[j+2] = -t[j]) exists, replace t[j..j+2] by t[j+1] for the oldest (m=1) / newest (m=2) one;
 *           otherwise delete the oldest step. Then canonicalise: lexicographically least image of the word
 *           under signed axis permutations, in the code order 0<1<2<...; computed greedily (first use of an
 *           axis -> next free axis with '+' sign), checked against brute force with -DBRUTE at small k.
 *   discovery order: states in order of discovery; for each state, c = 0..2d-1, m = 0..2, every child is
 *           looked up and appended if new (also for modes whose child equals another mode's).
 *   producer's merged list: per state, (child_0,child_1,child_2) triples over allowed c in order of c,
 *           equal triples merged with multiplicity; one 2-bit mode per merged transition.
 *
 * Usage: stream_verify D K P/Q xfile|xpart0,xpart1,... [choicefile]
 * Memory: 8 B key + 8 B x + 1 B degree per state, a 4 B * 2^HBITS hash table, the choice bits.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

typedef unsigned __int128 u128;
static int D, K, ND;

/* ---- words: up to 15 steps, 4 bits each, value code+1, step i at bits 4i (oldest = step 0) ---- */
static inline uint64_t enc(const int8_t *w, int L) {
    uint64_t k = 0; for (int i = L - 1; i >= 0; i--) k = (k << 4) | (uint64_t)(w[i] + 1); return k;
}
static inline int dec(uint64_t k, int8_t *w) { int L = 0; while (k) { w[L++] = (int8_t)((k & 15) - 1); k >>= 4; } return L; }

/* greedy canonical form; also returns the map so the caller can check it is a signed permutation */
static inline void canon(const int8_t *t, int n, int8_t *out, int *amap, int *aflip) {
    int nxt = 0;
    for (int a = 0; a < D; a++) amap[a] = -1;
    for (int j = 0; j < n; j++) {
        int a = t[j] >> 1, s = t[j] & 1;
        if (amap[a] < 0) { amap[a] = nxt++; aflip[a] = s; }
        out[j] = (int8_t)(2 * amap[a] + (s ^ aflip[a]));
    }
}

/* child (pre-canonical) of word w under step c, mode m; caller has checked c is allowed */
static inline int child_raw(const int8_t *w, int L, int c, int m, int8_t *t) {
    int n = L + 1; memcpy(t, w, L); t[L] = (int8_t)c;
    for (;;) {
        int sum[16] = {0}, l1 = 0;
        for (int j = 0; j < n; j++) sum[t[j] >> 1] += (t[j] & 1) ? -1 : 1;
        for (int a = 0; a < D; a++) l1 += abs(sum[a]);
        if (n + l1 <= K) return n;
        int jj = -1;
        if (m) for (int j = 0; j + 2 < n; j++) if (t[j + 2] == (t[j] ^ 1)) { jj = j; if (m == 1) break; }
        if (jj >= 0) { t[jj] = t[jj + 1]; memmove(t + jj + 1, t + jj + 3, n - jj - 3); n -= 2; }
        else { memmove(t, t + 1, n - 1); n -= 1; }
    }
}

/* positions of the vertices of a word relative to its endpoint, as packed grid indices */
#define R 17
#define G (2 * R + 1)
static inline void positions(const int8_t *w, int L, int32_t *pos) {
    int p[16] = {0};
    pos[L] = 0; for (int a = 0; a < D; a++) pos[L] = pos[L] * G + R;
    for (int j = L - 1; j >= 0; j--) {
        p[w[j] >> 1] -= (w[j] & 1) ? -1 : 1;
        int32_t g = 0; for (int a = 0; a < D; a++) g = g * G + (p[a] + R);
        pos[j] = g;
    }
}
static inline int32_t dirpos(int c) { int32_t g = 0; for (int a = 0; a < D; a++) g = g * G + R + (a == (c >> 1) ? ((c & 1) ? -1 : 1) : 0); return g; }

/* ---- hash map key -> discovery index ---- */
static uint64_t *KEY, NS = 0, CAP; static uint32_t *HT; static uint64_t HMASK;
static inline uint64_t hh(uint64_t x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
static inline uint32_t insert(uint64_t k) {
    uint64_t h = hh(k) & HMASK;
    for (;;) { uint32_t v = HT[h]; if (v == 0xffffffffu) break; if (KEY[v] == k) return v; h = (h + 1) & HMASK; }
    if (NS >= CAP || NS * 10 > (HMASK + 1) * 8) { fprintf(stderr, "capacity exceeded (raise SCAP/HBITS)\n"); exit(2); }
    KEY[NS] = k; HT[h] = (uint32_t)NS; return (uint32_t)NS++;
}
static inline uint32_t lookup(uint64_t k) {
    uint64_t h = hh(k) & HMASK;
    for (;;) { uint32_t v = HT[h]; if (v == 0xffffffffu) { fprintf(stderr, "lookup miss\n"); exit(6); } if (KEY[v] == k) return v; h = (h + 1) & HMASK; }
}

#ifdef BRUTE
static int lexless(const int8_t *a, const int8_t *b, int n) { for (int i = 0; i < n; i++) if (a[i] != b[i]) return a[i] < b[i]; return 0; }
static void brute_canon(const int8_t *t, int n, int8_t *best) {
    int perm[8]; for (int i = 0; i < D; i++) perm[i] = i; int first = 1; int8_t u[16];
    /* all permutations by lexicographic next_permutation */
    for (;;) {
        for (int sg = 0; sg < (1 << D); sg++) {
            for (int j = 0; j < n; j++) { int a = t[j] >> 1, s = t[j] & 1; u[j] = (int8_t)(2 * perm[a] + (s ^ ((sg >> a) & 1))); }
            if (first || lexless(u, best, n)) { memcpy(best, u, n); first = 0; }
        }
        int i = D - 2; while (i >= 0 && perm[i] > perm[i + 1]) i--; if (i < 0) break;
        int j = D - 1; while (perm[j] < perm[i]) j--; int z = perm[i]; perm[i] = perm[j]; perm[j] = z;
        for (int a = i + 1, b = D - 1; a < b; a++, b--) { z = perm[a]; perm[a] = perm[b]; perm[b] = z; }
    }
}
#endif

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: stream_verify D K P/Q xfile[,part,...] [choicefile]\n"); return 1; }
    D = atoi(argv[1]); K = atoi(argv[2]); ND = 2 * D;
    unsigned long long P, Q; if (sscanf(argv[3], "%llu/%llu", &P, &Q) != 2 || !P || !Q) { fprintf(stderr, "bad claim\n"); return 1; }
    if (D > 5 || K > 16 || ND + 1 > 15) { fprintf(stderr, "range\n"); return 1; }
    double t0 = omp_get_wtime();
    /* load x (parts concatenated) */
    uint64_t nx = 0; uint64_t *x = NULL;
    {
        char *list = strdup(argv[4]); char *save = NULL; uint64_t got = 0; int first = 1; uint8_t *buf = NULL; uint64_t bytes = 0, need = 0;
        for (char *f = strtok_r(list, ",", &save); f; f = strtok_r(NULL, ",", &save)) {
            FILE *fi = fopen(f, "rb"); if (!fi) { fprintf(stderr, "open %s\n", f); return 1; }
            if (first) { if (fread(&nx, 8, 1, fi) != 1) return 1; need = nx * 8; buf = malloc(need); if (!buf) { fprintf(stderr, "oom x\n"); return 2; } first = 0; }
            size_t r; while ((r = fread(buf + bytes, 1, need - bytes < (1u << 26) ? need - bytes : (1u << 26), fi)) > 0) bytes += r;
            if (fgetc(fi) != EOF) { fprintf(stderr, "x file longer than header says\n"); return 1; }
            fclose(fi); got++;
        }
        if (bytes != need) { fprintf(stderr, "x short: %llu of %llu bytes\n", (unsigned long long)bytes, (unsigned long long)need); return 1; }
        x = (uint64_t *)buf; free(list);
        printf("x: %llu entries from %llu file(s)\n", (unsigned long long)nx, (unsigned long long)got);
    }
    /* choice file */
    uint64_t ntc = 0; uint8_t *cb = NULL;
    if (argc > 5) {
        FILE *fi = fopen(argv[5], "rb"); if (!fi || fread(&ntc, 8, 1, fi) != 1) { fprintf(stderr, "choice file\n"); return 1; }
        uint64_t nb = (ntc + 3) / 4; cb = malloc(nb); if (!cb || fread(cb, 1, nb, fi) != nb || fgetc(fi) != EOF) { fprintf(stderr, "choice size\n"); return 1; }
        fclose(fi); printf("choices: %llu transitions\n", (unsigned long long)ntc);
    }
    CAP = nx + 16; KEY = malloc(CAP * 8);
    int hb = 20; while ((1ULL << hb) < CAP * 3 / 2) hb++; HMASK = (1ULL << hb) - 1;
    HT = malloc((HMASK + 1) * 4); memset(HT, 0xff, (HMASK + 1) * 4);
    uint8_t *deg = malloc(CAP);
    if (!KEY || !HT || !deg) { fprintf(stderr, "oom\n"); return 2; }
    int32_t DP[16]; for (int c = 0; c < ND; c++) DP[c] = dirpos(c);

    /* ---- phase 1 (serial): discovery order, merged degree per state ---- */
    insert(0);
    for (uint64_t q = 0; q < NS; q++) {
        int8_t w[16], t[16], cw[16]; int L = dec(KEY[q], w); int32_t pos[17]; positions(w, L, pos);
        uint32_t tri[16][3]; int nl = 0;
        for (int c = 0; c < ND; c++) {
            int ok = 1; for (int j = 0; j < L; j++) if (pos[j] == DP[c]) { ok = 0; break; }
            if (!ok) continue;
            uint32_t tr[3];
            for (int m = 0; m < 3; m++) {
                int n = child_raw(w, L, c, m, t); int am[16], af[16]; canon(t, n, cw, am, af);
                tr[m] = insert(enc(cw, n));
            }
            int j; for (j = 0; j < nl; j++) if (tri[j][0] == tr[0] && tri[j][1] == tr[1] && tri[j][2] == tr[2]) break;
            if (j == nl) { memcpy(tri[nl], tr, sizeof tr); nl++; }
        }
        deg[q] = (uint8_t)nl;
        if ((q & ((1 << 24) - 1)) == 0 && q) { printf("  phase1 q=%llu NS=%llu [%.0fs]\n", (unsigned long long)q, (unsigned long long)NS, omp_get_wtime() - t0); fflush(stdout); }
    }
    uint64_t n = NS;
    printf("phase 1: states %llu (x has %llu) [%.0fs]\n", (unsigned long long)n, (unsigned long long)nx, omp_get_wtime() - t0); fflush(stdout);
    if (n != nx) { printf("FAIL: state count differs from the certificate's\n"); return 4; }
    /* block offsets into the merged transition list */
    const uint64_t BL = 4096; uint64_t nbk = (n + BL - 1) / BL; uint64_t *boff = malloc((nbk + 1) * 8); uint64_t ntr = 0;
    for (uint64_t q = 0; q < n; q++) { if (q % BL == 0) boff[q / BL] = ntr; ntr += deg[q]; }
    boff[nbk] = ntr;
    printf("merged transitions %llu%s\n", (unsigned long long)ntr, cb ? (ntr == ntc ? " (= choice file)" : " (DIFFERS from choice file)") : "");
    if (cb && ntr != ntc) { printf("FAIL: transition count\n"); return 4; }

    /* ---- phase 2 (parallel): exact checks ---- */
    uint64_t badA = 0, badB = 0, zero = 0, unsound = 0, badcanon = 0, badchoice = 0, nallowed = 0;
    uint64_t bnA = 0, bdA = 1, bnB = 0, bdB = 1;   /* max ratios (num/den) */
    #pragma omp parallel reduction(+:badA,badB,zero,unsound,badcanon,badchoice,nallowed)
    {
        size_t GS = 1; for (int a = 0; a < D; a++) GS *= G; uint32_t *stamp = calloc(GS, 4); uint32_t sv = 0;
        uint64_t lnA = 0, ldA = 1, lnB = 0, ldB = 1;
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t b = 0; b < nbk; b++) {
            uint64_t tix = boff[b];
            for (uint64_t q = b * BL; q < n && q < (b + 1) * BL; q++) {
                int8_t w[16], e[16], t[16], cw[16]; int L = dec(KEY[q], w); int32_t pos[17], pe[17], pt[17]; positions(w, L, pos);
                if (x[q] == 0) zero++;
                uint32_t tri[16][3]; int mult[16]; int nl = 0; u128 sA = 0;
                for (int c = 0; c < ND; c++) {
                    int ok = 1; for (int j = 0; j < L; j++) if (pos[j] == DP[c]) { ok = 0; break; }
                    if (!ok) continue;
                    nallowed++;
                    memcpy(e, w, L); e[L] = (int8_t)c; positions(e, L + 1, pe);
                    if (++sv == 0) { memset(stamp, 0, GS * 4); sv = 1; }
                    for (int j = 0; j <= L + 1; j++) stamp[pe[j]] = sv;
                    uint32_t tr[3]; uint64_t mn = UINT64_MAX;
                    for (int m = 0; m < 3; m++) {
                        int nn = child_raw(w, L, c, m, t); int am[16], af[16]; canon(t, nn, cw, am, af);
                        /* soundness: every vertex of the child word (before relabelling) was visited */
                        positions(t, nn, pt); for (int j = 0; j <= nn; j++) if (stamp[pt[j]] != sv) { unsound++; break; }
                        /* relabelling is a signed permutation of the axes */
                        { int used[16] = {0}; for (int a = 0; a < D; a++) if (am[a] >= 0) { if (am[a] >= D || used[am[a]]++) badcanon++; } }
#ifdef BRUTE
                        { int8_t bc[16]; brute_canon(t, nn, bc); if (nn && memcmp(bc, cw, nn)) badcanon++; }
#endif
                        tr[m] = lookup(enc(cw, nn));
                        if (x[tr[m]] < mn) mn = x[tr[m]];
                    }
                    sA += mn;
                    int j; for (j = 0; j < nl; j++) if (tri[j][0] == tr[0] && tri[j][1] == tr[1] && tri[j][2] == tr[2]) break;
                    if (j == nl) { memcpy(tri[nl], tr, sizeof tr); mult[nl] = 1; nl++; } else mult[j]++;
                }
                if (nl != deg[q]) badchoice++;
                if (sA * Q > (u128)P * x[q]) badA++;
                if (sA * ldA > (u128)lnA * x[q]) { lnA = (uint64_t)sA; ldA = x[q]; }
                if (cb) {
                    u128 sB = 0;
                    for (int j = 0; j < nl; j++, tix++) { int m = (cb[tix >> 2] >> (2 * (tix & 3))) & 3; if (m > 2) { badchoice++; m = 0; } sB += (u128)mult[j] * x[tri[j][m]]; }
                    if (sB * Q > (u128)P * x[q]) badB++;
                    if (sB * ldB > (u128)lnB * x[q]) { lnB = (uint64_t)sB; ldB = x[q]; }
                }
            }
        }
        #pragma omp critical
        {
            if ((u128)lnA * bdA > (u128)bnA * ldA) { bnA = lnA; bdA = ldA; }
            if ((u128)lnB * bdB > (u128)bnB * ldB) { bnB = lnB; bdB = ldB; }
        }
        free(stamp);
    }
    printf("phase 2 [%.0fs]: rows %llu, allowed steps %llu\n", omp_get_wtime() - t0, (unsigned long long)n, (unsigned long long)nallowed);
    printf("  zero x entries: %llu\n  unsound children: %llu\n  bad relabelling: %llu\n  merged-list/choice mismatches: %llu\n",
           (unsigned long long)zero, (unsigned long long)unsound, (unsigned long long)badcanon, (unsigned long long)badchoice);
    printf("  min-x rule:          rows violating Q*(Mx) <= P*x: %llu; max (Mx)_s/x_s = %llu/%llu\n", (unsigned long long)badA, (unsigned long long)bnA, (unsigned long long)bdA);
    if (cb) printf("  producer's choices:  rows violating Q*(Mx) <= P*x: %llu; max (Mx)_s/x_s = %llu/%llu\n", (unsigned long long)badB, (unsigned long long)bnB, (unsigned long long)bdB);
    int pass = !zero && !unsound && !badcanon && !badA;
    printf("RESULT: %s mu(Z^%d) <= %llu/%llu  [wall %.0fs]\n", pass ? "CERTIFIED" : "NOT CERTIFIED", D, P, Q, omp_get_wtime() - t0);
    return pass ? 0 : 3;
}
