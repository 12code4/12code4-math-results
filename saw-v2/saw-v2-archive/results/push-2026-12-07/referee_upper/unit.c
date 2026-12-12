/* auto_c.c -- independent C implementation of the PT memory automaton with policy choices
 * (ledger checker saw-upper, 2026-11-26).  Same mathematical definition as auto_ref.py
 * (see its docstring); written without the lab's pt_auto.c.  Differences in method:
 *   - all 2d (or 6) directions are enumerated (no fresh-axis multiplicity trick); transitions
 *     of one state with the same (mode0, mode1, mode2) child triple are merged;
 *   - triangular lattice in cube coordinates, distance max|.|; Z^d distance L1;
 *   - canonical form: lexicographic minimum of the step word over the point group:
 *     tri: brute force over the 12 elements; Z^d: greedy first-use relabelling, which equals
 *     the lexicographic minimum for the code order (+e0,-e0,+e1,-e1,...) -- checked against
 *     brute force over all 2^d d! elements when CHECKCANON=1 (d <= 5).
 *   - exact certificate: x = floor(v 2^40) + 1, refinement x <- max(x, ceil(Mx/lam')),
 *     then max_s (Mx)_s / x_s by 128-bit cross multiplication, and a check of each claimed
 *     fraction p/q given on the command line: (Mx)_s * q <= p * x_s on the reachable set.
 * Usage: auto_c zd D K POLICY [dumpfile] [p/q ...] | auto_c tri K POLICY [dumpfile] [p/q ...]
 *        POLICY 0 = plain, 3 = {plain, oldest contraction, newest contraction}
 *        dumpfile "-" = none.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef unsigned __int128 u128;
static int TRI = 0, D, K, ND, BITS, POL, CHECKCANON = 0;
static int DIRV[32][12];
static int NEG[32];

static int distv(const int *p) {
    int s = 0;
    if (TRI) { for (int i = 0; i < 3; i++) if (abs(p[i]) > s) s = abs(p[i]); return s; }
    for (int i = 0; i < D; i++) s += abs(p[i]);
    return s;
}
static int dirindex(const int *p) {
    for (int c = 0; c < ND; c++) { int e = 1; for (int i = 0; i < D; i++) if (DIRV[c][i] != p[i]) e = 0; if (e) return c; }
    return -1;
}
static uint64_t pack(const int *w, int L) {
    uint64_t x = 0; for (int i = 0; i < L; i++) x = (x << BITS) | (uint64_t)(w[i] + 1); return x;
}
static int unpack(uint64_t x, int *w) {
    int t[64], L = 0; uint64_t m = (1ULL << BITS) - 1;
    while (x) { t[L++] = (int)(x & m) - 1; x >>= BITS; }
    for (int i = 0; i < L; i++) w[i] = t[L - 1 - i];
    return L;
}
static int cmpw(const int *a, const int *b, int L) { for (int i = 0; i < L; i++) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1; return 0; }

/* brute-force lexmin over signed permutations (d <= 5), for checking */
static void lexmin_zd_brute(const int *w, int L, int *out) {
    int perm[12], best[64], t[64], first = 1;
    for (int i = 0; i < D; i++) perm[i] = i;
    /* iterate permutations by Heap's algorithm over index array, signs by bitmask */
    int c[12] = {0}, i = 0;
    for (;;) {
        for (int sg = 0; sg < (1 << D); sg++) {
            for (int j = 0; j < L; j++) { int a = w[j] / 2, s = w[j] % 2; t[j] = 2 * perm[a] + (s ^ ((sg >> a) & 1)); }
            if (first || cmpw(t, best, L) < 0) { memcpy(best, t, sizeof(int) * L); first = 0; }
        }
        while (i < D && c[i] >= i) { c[i] = 0; i++; }
        if (i >= D) break;
        if (i % 2 == 0) { int z = perm[0]; perm[0] = perm[i]; perm[i] = z; } else { int z = perm[c[i]]; perm[c[i]] = perm[i]; perm[i] = z; }
        c[i]++; i = 0;
    }
    memcpy(out, best, sizeof(int) * L);
}
static uint64_t canon(const int *w, int L) {
    int t[64];
    if (TRI) {
        int best[64], first = 1;
        for (int r = 0; r < 6; r++) for (int f = 0; f < 2; f++) {
            for (int j = 0; j < L; j++) t[j] = ((f ? 6 - w[j] : w[j]) + r) % 6;
            if (first || cmpw(t, best, L) < 0) { memcpy(best, t, sizeof(int) * L); first = 0; }
        }
        return pack(best, L);
    }
    int map[12], flip[12], nxt = 0;
    for (int a = 0; a < D; a++) map[a] = -1;
    for (int j = 0; j < L; j++) {
        int a = w[j] / 2, s = w[j] % 2;
        if (map[a] < 0) { map[a] = nxt++; flip[a] = s; }
        t[j] = 2 * map[a] + (s ^ flip[a]);
    }
    if (CHECKCANON) {
        int b[64]; lexmin_zd_brute(w, L, b);
        if (cmpw(b, t, L)) { fprintf(stderr, "CANON MISMATCH\n"); exit(5); }
    }
    return pack(t, L);
}

/* child of word w (length L) under direction c in mode m; returns 0 if the step is forbidden */
static int child(const int *w, int L, int c, int m, uint64_t *key) {
    int p[12] = {0};
    for (int j = L - 1; j >= 0; j--) {              /* p = position of v_j relative to the end */
        for (int i = 0; i < D; i++) p[i] -= DIRV[w[j]][i];
        int e = 1; for (int i = 0; i < D; i++) if (p[i] != DIRV[c][i]) { e = 0; break; }
        if (e) return 0;
    }
    int t[64], n = L + 1;
    memcpy(t, w, sizeof(int) * L); t[L] = c;
    for (;;) {
        if (n == 0) break;
        int o[12] = {0};
        for (int j = 0; j < n; j++) for (int i = 0; i < D; i++) o[i] -= DIRV[t[j]][i];
        if (n + distv(o) <= K) break;
        if (m) {
            int jj = -1;
            if (TRI) {
                for (int j = 0; j + 1 < n; j++) {
                    int s[12]; for (int i = 0; i < D; i++) s[i] = DIRV[t[j]][i] + DIRV[t[j + 1]][i];
                    if (dirindex(s) >= 0) { jj = j; if (m == 1) break; }
                }
                if (jj >= 0) {
                    int s[12]; for (int i = 0; i < D; i++) s[i] = DIRV[t[jj]][i] + DIRV[t[jj + 1]][i];
                    t[jj] = dirindex(s);
                    for (int j = jj + 1; j + 1 < n; j++) t[j] = t[j + 1];
                    n -= 1; continue;
                }
            } else {
                for (int j = 0; j + 2 < n; j++) if (t[j + 2] == NEG[t[j]]) { jj = j; if (m == 1) break; }
                if (jj >= 0) {
                    t[jj] = t[jj + 1];
                    for (int j = jj + 1; j + 2 < n; j++) t[j] = t[j + 2];
                    n -= 2; continue;
                }
            }
        }
        for (int j = 0; j + 1 < n; j++) t[j] = t[j + 1];
        n--;
    }
    *key = canon(t, n);
    return 1;
}

/* hash: key -> index */
static uint64_t *KEY; static uint32_t *HT; static uint64_t HM, NS = 0, CAP; static int HB = 22;
static uint64_t mix(uint64_t x) { x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31); }
static void rehash(void) {
    free(HT); HM = (1ULL << HB) - 1; HT = malloc((HM + 1) * 4); memset(HT, 0xff, (HM + 1) * 4);
    for (uint64_t i = 0; i < NS; i++) { uint64_t h = mix(KEY[i]) & HM; while (HT[h] != 0xffffffffu) h = (h + 1) & HM; HT[h] = (uint32_t)i; }
}
static uint32_t getidx(uint64_t k) {
    uint64_t h = mix(k) & HM;
    while (HT[h] != 0xffffffffu) { if (KEY[HT[h]] == k) return HT[h]; h = (h + 1) & HM; }
    if (NS == CAP) { CAP = CAP * 3 / 2; KEY = realloc(KEY, CAP * 8); if (!KEY) { fprintf(stderr, "oom\n"); exit(2); } }
    KEY[NS] = k; HT[h] = (uint32_t)NS; NS++;
    if (NS * 4 > (HM + 1) * 3) { HB++; rehash(); }
    return (uint32_t)(NS - 1);
}
int main(void){
  D=4; ND=8; K=16; for (int c=0;c<ND;c++){memset(DIRV[c],0,sizeof DIRV[c]); DIRV[c][c/2]=(c%2)?-1:1; NEG[c]=c^1;}
  BITS=4; CHECKCANON=1; srand(12345); long tests=0, maxbits=0;
  for (int it=0; it<300000; it++){
    int w[64], L=0, pos[20][4]={{0}}; 
    while (L<15){ int c=rand()%ND, np[4]; for(int i=0;i<4;i++) np[i]=pos[L][i]+DIRV[c][i];
      int hit=0; for(int j=0;j<=L;j++){int e=1; for(int i=0;i<4;i++) if(pos[j][i]!=np[i]) e=0; if(e) hit=1;}
      if(hit){ if(rand()%50==0) break; else continue;} w[L]=c; L++; memcpy(pos[L],np,sizeof np); }
    uint64_t k=pack(w,L); int u[64]; int L2=unpack(k,u);
    if (L2!=L || cmpw(u,w,L)) { printf("PACK FAIL L=%d\n",L); return 1; }
    uint64_t ck=canon(w,L); int cw[64]; int L3=unpack(ck,cw); if(L3!=L){printf("CANON LEN FAIL\n");return 1;}
    if (L==15 && (k>>56)) maxbits++;
    /* also exercise child() at K=16 for all directions and modes */
    for (int c=0;c<ND;c++) for(int m=0;m<3;m++){ uint64_t key; if(child(w,L,c,m,&key)){ int t[64]; int Lt=unpack(key,t); if(Lt>15){printf("LONG %d\n",Lt);return 1;} } }
    tests++;
  }
  printf("ok tests %ld, 60-bit keys %ld\n", tests, maxbits); return 0; }
