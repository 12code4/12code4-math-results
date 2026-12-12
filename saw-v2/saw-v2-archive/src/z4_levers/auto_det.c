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
static int DMAX = 3; static int TRI = 0, D, K, ND, BITS, POL, CHECKCANON = 0;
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
                int u = -1, mm = 0;
                for (int q = 0; q < n && jj < 0; q++) for (int g = 3; g <= DMAX; g += 2) {
                    int j = (m == 1) ? q : n - g - q;
                    if (j < 0 || j + g > n) continue;
                    int s[12] = {0}; for (int r = j; r < j + g; r++) for (int i = 0; i < D; i++) s[i] += DIRV[t[r]][i];
                    int di = dirindex(s);
                    if (di >= 0) { jj = j; u = di; mm = g; break; }
                }
                if (jj >= 0) {
                    t[jj] = u;
                    for (int j = jj + 1; j + mm - 1 < n; j++) t[j] = t[j + mm - 1];
                    n -= mm - 1; continue;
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

/* ---------------------------------------------------------------------------------------------
 * auto_lean.c: memory-lean form of the ledger's independent auto_c.c (file auto_c_orig.c, sha256
 * c46a6b21..., as archived with Zenodo 10.5281/zenodo.24624179).  Everything above this line is
 * auto_c.c verbatim.  The mathematics, state numbering (BFS order), transition merging, policy rule,
 * x-construction, refinement and exact checks are unchanged.  Only the storage differs:
 *   - per transition only the CURRENT child column (uint32) and the multiplicity (uint8) are stored;
 *     the three mode children of a transition are recomputed from the state's key when the policy
 *     is updated (same enumeration order, same merging, so the same transition list);
 *   - row pointers are kept per block of 256 states plus a per-state degree byte;
 *   - power sweeps and policy updates run under OpenMP (Jacobi sweep: same sums in the same order,
 *     so the same floating-point results as the serial code); refinement and checks stay serial.
 * Since a policy update only moves to a strictly smaller v (factor 1-1e-12), the mode index changes
 * iff the column changes, so tracking the column reproduces auto_c's switch counts and fixed point.
 * Extra output: optional binary files of the final mode choice per transition (2 bits) and of x.
 * Usage: auto_lean zd D K POLICY [p/q ...] | auto_lean tri K POLICY [p/q ...]
 *   env: SCAP (state capacity), TCAP (transition capacity), HBITS (hash bits), CHOICEOUT, XOUT
 * ------------------------------------------------------------------------------------------- */
#include <omp.h>
static uint32_t findidx(uint64_t k) {     /* lookup only; thread-safe after the build */
    uint64_t h = mix(k) & HM;
    while (HT[h] != 0xffffffffu) { if (KEY[HT[h]] == k) return HT[h]; h = (h + 1) & HM; }
    fprintf(stderr, "findidx: key not found\n"); exit(6);
}
#define BLK 256
static uint64_t n, nt;
static uint8_t *deg, *mu;
static uint32_t *col, *bp;   /* bp[b] = first transition of block b */
static int NM;

/* merged transition list of state q, as in auto_c; returns nl, fills tr[j][m], lm[j] */
static int trans_of(uint64_t q, uint32_t tr[][3], int *lm, int insert) {
    int w[64]; int L = unpack(KEY[q], w); int nl = 0;
    for (int c = 0; c < ND; c++) {
        uint32_t t3[3]; int ok = 1;
        for (int m = 0; m < NM; m++) {
            uint64_t key;
            if (!child(w, L, c, m, &key)) { ok = 0; break; }
            t3[m] = insert ? getidx(key) : findidx(key);
        }
        if (!ok) continue;
        int j;
        for (j = 0; j < nl; j++) { int e = 1; for (int m = 0; m < NM; m++) if (tr[j][m] != t3[m]) e = 0; if (e) break; }
        if (j < nl) lm[j]++; else { memcpy(tr[nl], t3, sizeof t3); lm[nl++] = 1; }
    }
    return nl;
}

int main(int argc, char **argv) {
    int a = 1;
    if (!strcmp(argv[a], "tri")) { TRI = 1; a++; K = atoi(argv[a++]); }
    else { a++; D = atoi(argv[a++]); K = atoi(argv[a++]); }
    POL = atoi(argv[a++]);
    if (TRI) {
        int v[6][3] = {{1,-1,0},{1,0,-1},{0,1,-1},{-1,1,0},{-1,0,1},{0,-1,1}};
        D = 3; ND = 6; for (int c = 0; c < 6; c++) { for (int i = 0; i < 3; i++) DIRV[c][i] = v[c][i]; NEG[c] = (c + 3) % 6; }
    } else {
        ND = 2 * D;
        for (int c = 0; c < ND; c++) { memset(DIRV[c], 0, sizeof DIRV[c]); DIRV[c][c / 2] = (c % 2) ? -1 : 1; NEG[c] = c ^ 1; }
    }
    BITS = ND + 1 <= 7 ? 3 : ND + 1 <= 15 ? 4 : 5;
    if ((K - 1) * BITS > 63) { fprintf(stderr, "K too large\n"); return 1; }
    NM = POL ? 3 : 1;
    double t0 = omp_get_wtime();
    CAP = getenv("SCAP") ? strtoull(getenv("SCAP"), NULL, 10) : (1 << 20);
    KEY = malloc(CAP * 8); HT = NULL;
    if (getenv("HBITS")) HB = atoi(getenv("HBITS"));
    if (getenv("DMAX")) DMAX = atoi(getenv("DMAX")); fprintf(stderr, "DMAX %d\n", DMAX);
    rehash();
    uint64_t tcap = getenv("TCAP") ? strtoull(getenv("TCAP"), NULL, 10) : (1 << 22);
    col = malloc(tcap * 4); mu = malloc(tcap);
    uint64_t dcap = CAP; deg = malloc(dcap); uint64_t bcap = CAP / BLK + 2; bp = malloc(bcap * 4);
    if (!KEY || !col || !mu || !deg || !bp) { fprintf(stderr, "oom at start\n"); return 2; }
    getidx(0);
    nt = 0;
    for (uint64_t q = 0; q < NS; q++) {
        if (q + 1 > dcap) { dcap = dcap * 3 / 2; deg = realloc(deg, dcap); }
        if (q / BLK + 2 > bcap) { bcap = bcap * 3 / 2; bp = realloc(bp, bcap * 4); }
        if (q % BLK == 0) bp[q / BLK] = (uint32_t)nt;
        uint32_t tr[32][3]; int lm[32];
        int nl = trans_of(q, tr, lm, 1);
        if (nt + nl > tcap) { tcap = tcap * 3 / 2; col = realloc(col, tcap * 4); mu = realloc(mu, tcap); if (!col || !mu) { fprintf(stderr, "oom\n"); return 2; } }
        if (nt + nl >= 0xffffffffULL) { fprintf(stderr, "too many transitions for uint32\n"); return 2; }
        for (int j = 0; j < nl; j++) { col[nt] = tr[j][0]; mu[nt] = (uint8_t)lm[j]; nt++; }
        deg[q] = (uint8_t)nl;
    }
    if (getenv("DUMP")) { FILE *f = fopen(getenv("DUMP"), "wb"); uint64_t ns = NS; fwrite(&ns, 8, 1, f);
        for (uint64_t q = 0; q < NS; q++) { uint32_t tr[32][3]; int lm[32]; int nl = trans_of(q, tr, lm, 0); uint32_t z = nl; fwrite(&z, 4, 1, f);
            for (int j = 0; j < nl; j++) { fwrite(tr[j], 4, 3, f); z = lm[j]; fwrite(&z, 4, 1, f); } } fclose(f); }
    n = NS;
    bp[(n + BLK - 1) / BLK] = (uint32_t)nt;
    uint64_t nb = (n + BLK - 1) / BLK;
    printf("lean lattice %s%d k %d policy %d states %llu transitions %llu build %.1fs\n", TRI ? "tri" : "Z^", TRI ? 0 : D, K, POL,
           (unsigned long long)n, (unsigned long long)nt, omp_get_wtime() - t0);
    fflush(stdout);
    /* iterate rows: for block b, rows q in [b*BLK, min(n,(b+1)*BLK)), transitions from bp[b] */
    #define FOR_ROWS_IN_BLOCK(b, q, t0_, t1_) \
        for (uint64_t q = (b) * BLK, _e = ((b) + 1) * BLK < n ? ((b) + 1) * BLK : n, t0_ = bp[b], t1_ = 0; q < _e; t0_ = t1_, q++) \
            if ((t1_ = t0_ + deg[q]), 1)
    double *v = malloc(n * 8), *u = malloc(n * 8), lam = 0;
    if (!v || !u) { fprintf(stderr, "oom v\n"); return 2; }
    {   /* walk counts of the plain automaton (col = mode 0 now) */
        uint64_t *f = (uint64_t *)v, *g = (uint64_t *)u;
        for (uint64_t i = 0; i < n; i++) f[i] = 1;
        printf("a_n(plain):");
        for (int s = 1; s <= (K < 16 ? K : 16); s++) {
            #pragma omp parallel for schedule(dynamic, 64)
            for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, q, ta, tb) { uint64_t acc = 0; for (uint64_t t = ta; t < tb; t++) acc += (uint64_t)mu[t] * f[col[t]]; g[q] = acc; }
            uint64_t *z = f; f = g; g = z; printf(" %llu", (unsigned long long)f[0]);
        }
        printf("\n"); fflush(stdout);
    }
    for (uint64_t i = 0; i < n; i++) v[i] = 1;
    for (int rnd = 0; rnd < 60; rnd++) {
        double old = -1; int it;
        for (it = 0; it < 100000; it++) {
            double mx = 0;
            #pragma omp parallel for schedule(dynamic, 64) reduction(max:mx)
            for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, q, ta, tb) { double acc = v[q]; for (uint64_t t = ta; t < tb; t++) acc += mu[t] * v[col[t]]; u[q] = acc; if (acc > mx) mx = acc; }
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < n; i++) v[i] = u[i] / mx;
            lam = mx - 1;
            if (it > 50 && fabs(lam - old) < 1e-14) break;
            old = lam;
        }
        uint64_t sw = 0;
        if (POL) {
            #pragma omp parallel for schedule(dynamic, 64) reduction(+:sw)
            for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, q, ta, tb) {
                uint32_t tr[32][3]; int lm[32];
                int nl = trans_of(q, tr, lm, 0);
                if ((uint64_t)nl != tb - ta) { fprintf(stderr, "transition list mismatch at %llu\n", (unsigned long long)q); exit(7); }
                for (int j = 0; j < nl; j++) {
                    uint64_t t = ta + j; uint32_t cur = col[t]; uint32_t bc = cur;
                    for (int m = 0; m < NM; m++) if (v[tr[j][m]] < v[bc] * (1 - 1e-12)) bc = tr[j][m];
                    if (bc != cur) { col[t] = bc; sw++; }
                }
            }
        }
        printf("round %d iters %d lam %.12f switched %llu  [%.0fs]\n", rnd, it, lam, (unsigned long long)sw, omp_get_wtime() - t0); fflush(stdout);
        if (!sw) break;
    }
    /* optional: final mode choice per transition (smallest mode index whose child equals col), 2 bits each */
    if (getenv("CHOICEOUT") && POL) {
        uint64_t nbytes = (nt + 3) / 4; uint8_t *cb = calloc(nbytes, 1);
        #pragma omp parallel for schedule(dynamic, 64)
        for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, q, ta, tb) {
            uint32_t tr[32][3]; int lm[32]; int nl = trans_of(q, tr, lm, 0);
            for (int j = 0; j < nl; j++) { int m; for (m = 0; m < NM; m++) if (tr[j][m] == col[ta + j]) break;
                if (m == NM) { fprintf(stderr, "choice not found\n"); exit(8); }
                uint64_t t = ta + j; __atomic_fetch_or(&cb[t >> 2], (uint8_t)(m << (2 * (t & 3))), __ATOMIC_RELAXED); }
        }
        FILE *fo = fopen(getenv("CHOICEOUT"), "wb"); fwrite(&nt, 8, 1, fo); fwrite(cb, 1, nbytes, fo); fclose(fo); free(cb);
        printf("wrote mode choices (%llu transitions, 2 bits each) to %s\n", (unsigned long long)nt, getenv("CHOICEOUT"));
    }
    free(HT); HT = NULL;
    /* reachable set under the final policy */
    uint8_t *R = calloc(n, 1); uint64_t nr = 0;
    {   /* need per-state transition start: walk blocks */
        uint32_t *st = (uint32_t *)u; uint64_t sp = 0; st[sp++] = 0; R[0] = 1;
        while (sp) { uint32_t i = st[--sp]; uint64_t ta = bp[i / BLK]; for (uint64_t r = (i / BLK) * BLK; r < i; r++) ta += deg[r];
            for (uint64_t t = ta; t < ta + deg[i]; t++) { uint32_t j = col[t]; if (!R[j]) { R[j] = 1; st[sp++] = j; } } }
        for (uint64_t i = 0; i < n; i++) nr += R[i]; }
    printf("reachable %llu\n", (unsigned long long)nr);
    if (POL) {   /* walk counts of the final automaton; u is free here, v is needed below */
        uint64_t *f = (uint64_t *)u, *g = malloc(n * 8);
        if (!g) { printf("a_n(final): skipped (memory)\n"); }
        else {
            for (uint64_t i = 0; i < n; i++) f[i] = 1;
            printf("a_n(final):");
            for (int s = 1; s <= (K < 16 ? K : 16); s++) {
                #pragma omp parallel for schedule(dynamic, 64)
                for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, q, ta, tb) { uint64_t acc = 0; if (R[q]) for (uint64_t t = ta; t < tb; t++) acc += (uint64_t)mu[t] * f[col[t]]; g[q] = acc; }
                uint64_t *z = f; f = g; g = z; printf(" %llu", (unsigned long long)f[0]);
            }
            printf("\n"); if (g == (uint64_t *)u) free(f); else free(g);
        }
    }
    uint64_t *x = (uint64_t *)u;
    for (uint64_t i = 0; i < n; i++) x[i] = (uint64_t)floor(v[i] * 1099511627776.0) + 1;
    {   /* refinement with lam' = ceil(lam (1+1e-10) 2^30) / 2^30 (serial, in place, as auto_c) */
        uint64_t LP = (uint64_t)ceil(lam * (1 + 1e-10) * 1073741824.0);
        int pass, chg = 1;
        for (pass = 0; pass < 20000 && chg; pass++) {
            chg = 0;
            for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, i, ta, tb) {
                if (!R[i]) continue;
                u128 acc = 0; for (uint64_t t = ta; t < tb; t++) acc += (u128)mu[t] * x[col[t]];
                u128 need = ((acc << 30) + LP - 1) / LP;
                if (need > ((u128)1 << 58)) { printf("refinement diverged\n"); chg = 0; pass = 20000; goto refdone; }
                if (need > x[i]) { x[i] = (uint64_t)need; chg = 1; }
            }
        }
        refdone:
        printf("refine passes %d\n", pass);
    }
    uint64_t bn = 0, bd = 1;
    for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, i, ta, tb) {
        if (!R[i]) continue;
        u128 acc = 0; for (uint64_t t = ta; t < tb; t++) acc += (u128)mu[t] * x[col[t]];
        if (acc >> 63) { printf("overflow\n"); return 3; }
        if (acc * bd > (u128)bn * x[i]) { bn = (uint64_t)acc; bd = x[i]; }
    }
    u128 num = (u128)bn * 10000000000ULL, qq = num / bd; if (qq * bd < num) qq++;
    printf("float_lam %.12f\ncertified mu <= %llu/%llu = %llu.%010llu (rounded up)\n", lam, (unsigned long long)bn, (unsigned long long)bd,
           (unsigned long long)(qq / 10000000000ULL), (unsigned long long)(qq % 10000000000ULL));
    fflush(stdout);
    if (getenv("XOUT")) {   /* x over the reachable states, BFS order, uint64 little-endian */
        FILE *fo = fopen(getenv("XOUT"), "wb"); fwrite(&nr, 8, 1, fo);
        for (uint64_t i = 0; i < n; i++) if (R[i]) fwrite(&x[i], 8, 1, fo);
        fclose(fo); printf("wrote x (%llu reachable states) to %s\n", (unsigned long long)nr, getenv("XOUT"));
    }
    uint64_t *y = (uint64_t *)v;   /* v is no longer needed */
    for (; a < argc; a++) {     /* exact check of claimed fractions with OUR x */
        unsigned long long p, q; sscanf(argv[a], "%llu/%llu", &p, &q);
        memcpy(y, x, n * 8);
        int pass, chg = 1, div = 0;
        for (pass = 0; pass < 500 && chg; pass++) {
            chg = 0;
            for (uint64_t b = 0; b < nb && !div; b++) FOR_ROWS_IN_BLOCK(b, i, ta, tb) {
                if (!R[i]) continue;
                u128 acc = 0; for (uint64_t t = ta; t < tb; t++) acc += (u128)mu[t] * y[col[t]];
                u128 need = (acc * q + p - 1) / p;
                if (need > ((u128)1 << 58)) { div = 1; chg = 0; break; }
                if (need > y[i]) { y[i] = (uint64_t)need; chg = 1; }
            }
            if (div) { pass = 500; break; }
        }
        uint64_t bad = 0;
        for (uint64_t b = 0; b < nb; b++) FOR_ROWS_IN_BLOCK(b, i, ta, tb) {
            if (!R[i]) continue;
            u128 acc = 0; for (uint64_t t = ta; t < tb; t++) acc += (u128)mu[t] * y[col[t]];
            if (y[i] == 0 || acc * q > (u128)p * y[i]) bad++;
        }
        printf("claim %llu/%llu: refine passes %d%s; rows violating My <= claim*y: %llu -> %s\n", p, q, pass, div ? " (diverged)" : "",
               (unsigned long long)bad, bad ? "NOT CERTIFIED BY OUR AUTOMATON" : "CERTIFIED (exact, our automaton, our y)");
        fflush(stdout);
    }
    printf("wall %.1fs\n", omp_get_wtime() - t0);
    return 0;
}
