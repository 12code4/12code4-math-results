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

int main(int argc, char **argv) {
    int a = 1;
    if (!strcmp(argv[a], "tri")) { TRI = 1; a++; K = atoi(argv[a++]); }
    else { a++; D = atoi(argv[a++]); K = atoi(argv[a++]); }
    POL = atoi(argv[a++]);
    const char *dump = a < argc ? argv[a++] : "-";
    if (getenv("CHECKCANON")) CHECKCANON = atoi(getenv("CHECKCANON"));
    if (TRI) {
        int v[6][3] = {{1,-1,0},{1,0,-1},{0,1,-1},{-1,1,0},{-1,0,1},{0,-1,1}};
        D = 3; ND = 6; for (int c = 0; c < 6; c++) { for (int i = 0; i < 3; i++) DIRV[c][i] = v[c][i]; NEG[c] = (c + 3) % 6; }
    } else {
        ND = 2 * D;
        for (int c = 0; c < ND; c++) { memset(DIRV[c], 0, sizeof DIRV[c]); DIRV[c][c / 2] = (c % 2) ? -1 : 1; NEG[c] = c ^ 1; }
    }
    BITS = ND + 1 <= 7 ? 3 : ND + 1 <= 15 ? 4 : 5;
    if ((K - 1) * BITS > 63) { fprintf(stderr, "K too large\n"); return 1; }
    int NM = POL ? 3 : 1;
    clock_t t0 = clock();
    CAP = 1 << 20; KEY = malloc(CAP * 8); HT = NULL; rehash();
    uint64_t tcap = 1 << 22, nt = 0;
    if (getenv("TCAP")) tcap = strtoull(getenv("TCAP"), NULL, 10);
    if (getenv("SCAP")) { CAP = strtoull(getenv("SCAP"), NULL, 10); KEY = realloc(KEY, CAP * 8); }
    uint32_t *ch = malloc(tcap * NM * 4); uint8_t *mu = malloc(tcap);
    uint64_t pcap = CAP + 2; uint64_t *ptr = malloc(pcap * 8);
    getidx(0);
    int w[64];
    for (uint64_t q = 0; q < NS; q++) {
        if (q + 2 > pcap) { pcap = pcap * 3 / 2; ptr = realloc(ptr, pcap * 8); }
        ptr[q] = nt;
        int L = unpack(KEY[q], w);
        uint32_t loc[32][3]; int lm[32], nl = 0;
        for (int c = 0; c < ND; c++) {
            uint32_t tr[3]; int ok = 1;
            for (int m = 0; m < NM; m++) {
                uint64_t key;
                if (!child(w, L, c, m, &key)) { ok = 0; break; }
                tr[m] = getidx(key);
            }
            if (!ok) continue;
            int j;
            for (j = 0; j < nl; j++) { int e = 1; for (int m = 0; m < NM; m++) if (loc[j][m] != tr[m]) e = 0; if (e) break; }
            if (j < nl) lm[j]++; else { memcpy(loc[nl], tr, sizeof tr); lm[nl++] = 1; }
        }
        if (nt + nl > tcap) { tcap = tcap * 3 / 2; ch = realloc(ch, tcap * NM * 4); mu = realloc(mu, tcap); if (!ch || !mu) { fprintf(stderr, "oom\n"); return 2; } }
        for (int j = 0; j < nl; j++) { for (int m = 0; m < NM; m++) ch[nt * NM + m] = loc[j][m]; mu[nt] = (uint8_t)lm[j]; nt++; }
    }
    ptr[NS] = nt;
    free(HT); HT = NULL;
    uint64_t n = NS;
    printf("mine lattice %s%d k %d policy %d states %llu transitions %llu build %.1fs\n", TRI ? "tri" : "Z^", TRI ? 0 : D, K, POL,
           (unsigned long long)n, (unsigned long long)nt, (double)(clock() - t0) / CLOCKS_PER_SEC);
    fflush(stdout);
    uint8_t *cho = calloc(nt, 1);
    #define COL(t) ch[(t) * NM + cho[t]]
    /* walk counts of the plain automaton */
    {
        uint64_t *f = malloc(n * 8), *g = malloc(n * 8);
        for (uint64_t i = 0; i < n; i++) f[i] = 1;
        printf("a_n(plain):");
        for (int s = 1; s <= (K < 16 ? K : 16); s++) {
            for (uint64_t i = 0; i < n; i++) { uint64_t acc = 0; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += (uint64_t)mu[t] * f[ch[t * NM]]; g[i] = acc; }
            uint64_t *z = f; f = g; g = z; printf(" %llu", (unsigned long long)f[0]);
        }
        printf("\n"); free(f); free(g);
    }
    double *v = malloc(n * 8), *u = malloc(n * 8), lam = 0;
    for (uint64_t i = 0; i < n; i++) v[i] = 1;
    for (int rnd = 0; rnd < 60; rnd++) {
        double old = -1; int it;
        for (it = 0; it < 100000; it++) {
            double mx = 0;
            for (uint64_t i = 0; i < n; i++) { double acc = v[i]; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += mu[t] * v[COL(t)]; u[i] = acc; if (acc > mx) mx = acc; }
            for (uint64_t i = 0; i < n; i++) v[i] = u[i] / mx;
            lam = mx - 1;
            if (it > 50 && fabs(lam - old) < 1e-14) break;
            old = lam;
        }
        uint64_t sw = 0;
        if (POL) for (uint64_t t = 0; t < nt; t++) {
            int b = cho[t];
            for (int m = 0; m < NM; m++) if (v[ch[t * NM + m]] < v[ch[t * NM + b]] * (1 - 1e-12)) b = m;
            if (b != cho[t]) { cho[t] = (uint8_t)b; sw++; }
        }
        printf("round %d iters %d lam %.12f switched %llu\n", rnd, it, lam, (unsigned long long)sw); fflush(stdout);
        if (!sw) break;
    }
    /* reachable set under the final policy */
    uint8_t *R = calloc(n, 1); uint64_t nr = 0;
    { uint32_t *st = malloc(n * 4); uint64_t sp = 0; st[sp++] = 0; R[0] = 1;
      while (sp) { uint32_t i = st[--sp]; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) { uint32_t j = COL(t); if (!R[j]) { R[j] = 1; st[sp++] = j; } } }
      free(st); for (uint64_t i = 0; i < n; i++) nr += R[i]; }
    printf("reachable %llu\n", (unsigned long long)nr);
    if (POL) {   /* walk counts of the final automaton */
        uint64_t *f = malloc(n * 8), *g = malloc(n * 8);
        for (uint64_t i = 0; i < n; i++) f[i] = 1;
        printf("a_n(final):");
        for (int s = 1; s <= (K < 16 ? K : 16); s++) {
            for (uint64_t i = 0; i < n; i++) { uint64_t acc = 0; if (R[i]) for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += (uint64_t)mu[t] * f[COL(t)]; g[i] = acc; }
            uint64_t *z = f; f = g; g = z; printf(" %llu", (unsigned long long)f[0]);
        }
        printf("\n"); free(f); free(g);
    }
    uint64_t *x = malloc(n * 8);
    for (uint64_t i = 0; i < n; i++) x[i] = (uint64_t)floor(v[i] * 1099511627776.0) + 1;
    {   /* refinement with lam' = ceil(lam (1+1e-10) 2^30) / 2^30 */
        uint64_t LP = (uint64_t)ceil(lam * (1 + 1e-10) * 1073741824.0);
        int pass, chg = 1;
        for (pass = 0; pass < 20000 && chg; pass++) {
            chg = 0;
            for (uint64_t i = 0; i < n; i++) {
                if (!R[i]) continue;
                u128 acc = 0; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += (u128)mu[t] * x[COL(t)];
                u128 need = ((acc << 30) + LP - 1) / LP;
                if (need > ((u128)1 << 58)) { printf("refinement diverged\n"); chg = 0; pass = 20000; break; }
                if (need > x[i]) { x[i] = (uint64_t)need; chg = 1; }
            }
        }
        printf("refine passes %d\n", pass);
    }
    uint64_t bn = 0, bd = 1;
    for (uint64_t i = 0; i < n; i++) {
        if (!R[i]) continue;
        u128 acc = 0; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += (u128)mu[t] * x[COL(t)];
        if (acc >> 63) { printf("overflow\n"); return 3; }
        if (acc * bd > (u128)bn * x[i]) { bn = (uint64_t)acc; bd = x[i]; }
    }
    u128 num = (u128)bn * 10000000000ULL, qq = num / bd; if (qq * bd < num) qq++;
    printf("float_lam %.12f\ncertified mu <= %llu/%llu = %llu.%010llu (rounded up)\n", lam, (unsigned long long)bn, (unsigned long long)bd,
           (unsigned long long)(qq / 10000000000ULL), (unsigned long long)(qq % 10000000000ULL));
    for (; a < argc; a++) {     /* exact check of claimed fractions with OUR x */
        unsigned long long p, q; sscanf(argv[a], "%llu/%llu", &p, &q);
        /* refine a copy of x against the claimed value itself: y <- max(y, ceil(My q / p)) */
        uint64_t *y = malloc(n * 8); memcpy(y, x, n * 8);
        int pass, chg = 1, div = 0;
        for (pass = 0; pass < 500 && chg; pass++) {
            chg = 0;
            for (uint64_t i = 0; i < n; i++) {
                if (!R[i]) continue;
                u128 acc = 0; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += (u128)mu[t] * y[COL(t)];
                u128 need = (acc * q + p - 1) / p;
                if (need > ((u128)1 << 58)) { div = 1; chg = 0; pass = 500; break; }
                if (need > y[i]) { y[i] = (uint64_t)need; chg = 1; }
            }
        }
        uint64_t bad = 0;
        for (uint64_t i = 0; i < n; i++) {
            if (!R[i]) continue;
            u128 acc = 0; for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) acc += (u128)mu[t] * y[COL(t)];
            if (y[i] == 0 || acc * q > (u128)p * y[i]) bad++;
        }
        printf("claim %llu/%llu: refine passes %d%s; rows violating My <= claim*y: %llu -> %s\n", p, q, pass, div ? " (diverged)" : "",
               (unsigned long long)bad, bad ? "NOT CERTIFIED BY OUR AUTOMATON" : "CERTIFIED (exact, our automaton, our y)");
        free(y);
    }
    if (strcmp(dump, "-")) {   /* binary dump of the final restricted matrix for the Python exact checker */
        FILE *fo = fopen(dump, "wb");
        uint32_t *ren = malloc(n * 4); uint64_t c = 0;
        for (uint64_t i = 0; i < n; i++) ren[i] = R[i] ? (uint32_t)c++ : 0xffffffffu;
        uint64_t ne = 0; for (uint64_t i = 0; i < n; i++) if (R[i]) ne += ptr[i + 1] - ptr[i];
        fwrite(&nr, 8, 1, fo); fwrite(&ne, 8, 1, fo);
        for (uint64_t i = 0; i < n; i++) if (R[i]) fwrite(&x[i], 8, 1, fo);
        uint64_t acc = 0;
        for (uint64_t i = 0; i < n; i++) if (R[i]) { fwrite(&acc, 8, 1, fo); acc += ptr[i + 1] - ptr[i]; }
        fwrite(&acc, 8, 1, fo);
        for (uint64_t i = 0; i < n; i++) if (R[i]) for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) { uint32_t j = ren[COL(t)]; fwrite(&j, 4, 1, fo); }
        for (uint64_t i = 0; i < n; i++) if (R[i]) for (uint64_t t = ptr[i]; t < ptr[i + 1]; t++) fwrite(&mu[t], 1, 1, fo);
        fclose(fo); printf("dumped %llu states %llu entries to %s\n", (unsigned long long)nr, (unsigned long long)ne, dump);
    }
    printf("cpu %.1fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
