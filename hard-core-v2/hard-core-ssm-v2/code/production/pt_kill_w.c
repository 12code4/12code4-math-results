/* pt_kill_w.c -- hard-core project (2026-12-04): pt_kill.c plus the degree-weighted SSM criterion.
 * Extra modes (env), after building the automaton M of the pruned tree:
 *   WOPT="q lam_lo lam_hi"  float search for the lam where rho(diag(alpha_q(deg)) M) = 1 (heuristic)
 *   WCERT="P1 P2 P3 P4"    exact certificate that rho(diag(P_d/2^40) M) <= 1 - 2^-20, where P_d/2^40 are
 *                          rigorous upper bounds for alpha_q(d) = max_{k<=d} xi_q(k) (src/ssm/xi_bounds.py)
 *   DUMP=file              write the CSR matrix (rowp u64, col u32, mul u8) and exit
 * deg(s) = number of accepted steps from state s (with multiplicity), >= the number of free children.
 * --- pt_kill.c header follows ---
 * pt_kill.c -- hard-core project (2026-12-03): copy of saw-connective/src/pt_auto.c, restricted to Z^2,
 * extended with Weitz-tree pruning ("kills") for a history-dependent neighbour ordering.
 * Kill rule: walk vertex v_i (i>=1) ranks its neighbours by relative turn w.r.t. its incoming step:
 * rank[S], rank[L], rank[R] (env KILL_RANK, three digits for S,L,R; default 201).  A walk dies at v_j if
 * some v_i, i<j-1, adjacent to v_j has rank(dir v_i->v_{i+1}) < rank(dir v_i->v_j).  In the automaton a
 * kill is applied only when v_i and its incoming step are remembered, so every pruned walk is accepted.
 * Canonical form: rotations only (the rule is not reflection-symmetric).
 * --- original header follows ---
 * pt_auto.c -- Poenitz-Tittmann finite-memory automaton for SAW upper bounds,
 * with an exact Collatz-Wielandt certificate.  (Claude, 2026-10-15; spec S1 of
 * notes/literature-frontier-opus.md.  Reference implementation: pt_automaton.py.)
 *
 * State: the step string of the shortest walk suffix containing every visited
 * vertex v with ell(v) + dist(current, v) <= k (ell = steps since v).  A step onto
 * any suffix vertex is forbidden.  Suffix vertices are visited vertices, so every
 * SAW is accepted: c_n <= a_n = e_0^T M^n 1 (exact lumping by the point group).
 * If x > 0 and Mx <= lam x then a_n <= (x_0/min x) lam^n, so mu <= lam.
 *
 * Lattices: zd (Z^d, 2 <= d <= 6; canonical form = axes relabelled by first use,
 * first use of each axis positive) and tri (triangular; canonical form = lexicographic
 * minimum over the 12 point-group images).
 *
 * Usage: pt_auto zd D K [certfile]   |   pt_auto tri K [certfile]
 * Output: states, transitions, walk counts a_n for n <= K (compare with c_n),
 *         lam as an exact fraction and rounded up to 10 decimals.
 * Build:  gcc -O2 -fopenmp -o pt_auto pt_auto.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef unsigned __int128 u128;

static int LAT_TRI = 0, D = 2, K = 10, NDIR, BITS, BRIDGE = 0, POLICY = 0;
static int DV[32][16];              /* direction vectors */
static const int ANG[4] = {0, 2, 1, 3};   /* +x,-x,+y,-y -> angle index */
static const int FROMANG[4] = {0, 2, 1, 3};
static int RK[4] = {2, 0, 9, 1};          /* rank by relative turn: 0=S,1=L,2=back,3=R */
static int RKC[4][4]; static int USECTX = 0;  /* KILL_CTX: ranking chosen by the turn made at v_{i-1} (S,L,R) */
static int killcmp(int ctx, int ra_rel, int rb_rel) {   /* ctx -1: unknown -> kill only if all contexts kill */
    if (!USECTX) return RK[ra_rel] < RK[rb_rel];
    if (ctx >= 0) return RKC[ctx][ra_rel] < RKC[ctx][rb_rel];
    return RKC[0][ra_rel] < RKC[0][rb_rel] && RKC[1][ra_rel] < RKC[1][rb_rel] && RKC[3][ra_rel] < RKC[3][rb_rel];
}
static long long NKILL = 0;
static int EXTRA = 0;   /* POLICY 4: alternative child erases EXTRA more oldest steps (kill-safe forgetting) */

static int dist(const int *p) {
    if (LAT_TRI) {                 /* neighbours (1,0),(0,1),(-1,1) and negatives */
        int a = p[0], b = p[1];
        return (abs(a) + abs(b) + abs(a + b)) / 2;
    }
    int s = 0;
    for (int i = 0; i < D; i++) s += abs(p[i]);
    return s;
}

/* step string <-> uint64: step codes stored as (code+1) in BITS-bit fields,
 * first (oldest) step in the most significant used field; length is implicit. */
/* pt_kill: 2 bits per step with a leading sentinel 1 bit (Z^2 only); the empty string is 0.
 * Holds up to 31 steps, so K <= 32. */
static uint64_t enc(const int *s, int L) {
    if (L == 0) return 0;
    uint64_t x = 1;
    for (int i = 0; i < L; i++) x = (x << 2) | (uint64_t)s[i];
    return x;
}
static int dec(uint64_t x, int *s) {
    if (x == 0) return 0;
    int L = (63 - __builtin_clzll(x)) / 2;
    for (int i = L - 1; i >= 0; i--) { s[i] = (int)(x & 3); x >>= 2; }
    return L;
}

/* canonical forms */
static void canon_zd(int *s, int L) {
    int map[16], sg[16], u = 0;
    for (int a = 0; a < D; a++) map[a] = -1;
    for (int i = 0; i < L; i++) {
        int a = s[i] / 2, neg = s[i] % 2;
        if (map[a] < 0) { map[a] = u++; sg[a] = neg; }
        s[i] = 2 * map[a] + (neg ^ sg[a]);
    }
}
/* tri directions in angular order: 0:(1,0) 1:(0,1) 2:(-1,1) 3:(-1,0) 4:(0,-1) 5:(1,-1)
 * rotation i -> i+r, reflection i -> -i (mod 6) */
static uint64_t canon_tri(int *s, int L) {
    uint64_t best = UINT64_MAX; int t[64], bs[64];
    for (int refl = 0; refl < 2; refl++)
        for (int r = 0; r < 6; r++) {
            for (int i = 0; i < L; i++) t[i] = (((refl ? (6 - s[i]) % 6 : s[i]) + r) % 6);
            uint64_t e = enc(t, L);
            if (e < best) { best = e; memcpy(bs, t, sizeof(int) * L); }
        }
    memcpy(s, bs, sizeof(int) * L);
    return best;
}
static uint64_t canon(int *s, int L) {
    if (L == 0) return 0;
    int r = (4 - ANG[s[0]]) & 3;
    for (int i = 0; i < L; i++) s[i] = FROMANG[(ANG[s[i]] + r) & 3];
    return enc(s, L);
}

/* child of state (s,L) under direction c; returns 0 if forbidden */
static int child(const int *s, int L, int c, uint64_t *out) {
    int pos[64][16], cur[16] = {0};
    /* vertex positions relative to the current endpoint: pos[j] = -(s_{j}+...+s_{L-1}), j=0..L-1 */
    for (int j = L - 1; j >= 0; j--) {
        for (int i = 0; i < D; i++) cur[i] -= DV[s[j]][i];
        memcpy(pos[j], cur, sizeof(cur));
    }
    for (int j = 0; j < L; j++) {
        int eq = 1;
        for (int i = 0; i < D; i++) if (pos[j][i] != DV[c][i]) { eq = 0; break; }
        if (eq) return 0;
    }
    /* kill check: remembered vertex u_j (1 <= j <= L-1) adjacent to the new vertex DV[c] */
    for (int j = 1; j < L; j++) {
        int ddx = DV[c][0] - pos[j][0], ddy = DV[c][1] - pos[j][1];
        if (abs(ddx) + abs(ddy) != 1) continue;
        int b = ddx == 1 ? 0 : ddx == -1 ? 1 : ddy == 1 ? 2 : 3;
        int in = ANG[s[j - 1]];
        int ctx = (j >= 2) ? ((in - ANG[s[j - 2]]) & 3) : -1;
        if (killcmp(ctx, (ANG[s[j]] - in) & 3, (ANG[b] - in) & 3)) { NKILL++; return 0; }
    }
    int t[64], n = L + 1;
    memcpy(t, s, sizeof(int) * L); t[L] = c;
    /* oldest vertex relative to new endpoint: pos[0] - e_c ; trim while n + dist > K */
    int old[16];
    for (int i = 0; i < D; i++) old[i] = (L ? pos[0][i] : 0) - DV[c][i];
    int st = 0;
    while (n - st > 0) {
        int d0 = dist(old);
        if ((n - st) + d0 > K) {
            /* BRIDGE mode (Z^d only): before erasing the oldest vertex, contract a U-turn
             * a, b, -a  (v_j ~ v_{j+3}) to the single step b, forgetting v_{j+1}, v_{j+2}.
             * Remembered vertices stay visited ones (Lemma U); the oldest vertex is unchanged
             * because a and -a cancel.  BRIDGE = 1: oldest U-turn, 2: newest U-turn. */
            if (BRIDGE && !LAT_TRI) {
                int jj = -1;
                for (int j = st; j + 2 < n; j++)
                    if (t[j + 2] == (t[j] ^ 1)) { jj = j; if (BRIDGE == 1) break; }
                if (jj >= 0) {
                    int b = t[jj + 1];
                    memmove(t + jj + 1, t + jj + 3, sizeof(int) * (n - jj - 3));
                    t[jj] = b; n -= 2;
                    continue;
                }
            }
            /* Triangular analogue: a triangle shortcut, steps a, b at 120 degrees (b = a +- 2 mod 6)
             * with v_j ~ v_{j+2}, becomes the single step a + b (= a +- 1), forgetting v_{j+1}. */
            if (BRIDGE && LAT_TRI) {
                int jj = -1;
                for (int j = st; j + 1 < n; j++) {
                    int dd = (t[j + 1] - t[j] + 6) % 6;
                    if (dd == 2 || dd == 4) { jj = j; if (BRIDGE == 1) break; }
                }
                if (jj >= 0) {
                    int dd = (t[jj + 1] - t[jj] + 6) % 6;
                    int sum = (t[jj] + (dd == 2 ? 1 : 5)) % 6;
                    memmove(t + jj + 1, t + jj + 2, sizeof(int) * (n - jj - 2));
                    t[jj] = sum; n -= 1;
                    continue;
                }
            }
            for (int i = 0; i < D; i++) old[i] += DV[t[st]][i];
            st++;
        } else break;
    }
    for (int e = 0; e < EXTRA && n - st > 0; e++) st++;
    *out = canon(t + st, n - st);
    return 1;
}

/* open-addressing hash uint64 -> uint32 */
static uint32_t *HV; static uint64_t HMASK; static uint64_t *KEYS;
#define EMPTY 0xFFFFFFFFu
static uint64_t hmix(uint64_t x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
/* index-only table: slot holds a state index into KEYS (4 bytes per slot).
 * If the key is absent, *found = 0 and the caller must store the new index in the slot. */
static uint32_t *lookup(uint64_t key, int *found) {
    uint64_t h = hmix(key + 1) & HMASK;
    while (HV[h] != EMPTY && KEYS[HV[h]] != key) h = (h + 1) & HMASK;
    *found = HV[h] != EMPTY;
    return &HV[h];
}

/* state store (globals so that insert_key can grow them) */
static uint64_t *keys, *rowp, nst = 0, scap = 1 << 16; static int hb = 20;
static uint32_t insert_key(uint64_t ck) {
    int f; uint32_t *sl = lookup(ck, &f);
    if (f) return *sl;
    if (nst == scap) { scap += scap / 2; keys = realloc(keys, scap * 8); KEYS = keys; rowp = realloc(rowp, (scap + 1) * 8); }
    if (nst >= 0xFFFFFFF0ULL) { fprintf(stderr, "too many states for 32-bit indices\n"); exit(3); }
    if (!keys || !rowp) { fprintf(stderr, "out of memory (keys/rowp)\n"); exit(2); }
    uint32_t idx = (uint32_t)nst; *sl = idx; keys[nst++] = ck;
    if (nst * 10 > HMASK * 7) {          /* grow: rebuild from keys[] */
        hb++; HMASK = (1ULL << hb) - 1;
        free(HV);
        HV = malloc((HMASK + 1) * 4);
        if (!HV) { fprintf(stderr, "out of memory at %llu states\n", (unsigned long long)nst); exit(2); }
        memset(HV, 0xFF, (HMASK + 1) * 4);
        for (uint64_t r = 0; r < nst; r++) { uint32_t *z = lookup(keys[r], &f); *z = (uint32_t)r; }
    }
    return idx;
}


/* ---- degree-weighted SSM criterion (heuristic float stage) ----
 * xi_q(k) = sup_{t in (0,1)} k^{q-1} (t F/(1+F))^{q/2}, F = lam (1-t)^k;  alpha_q(d) = max_{k<=d} xi_q(k).
 * Criterion: rho(diag(alpha_q(deg s)) M) < 1 for some q in (1,2]. */
static double xiq(double q, int k, double lam) {
    double best = 0, bt = 0.5;
    for (int i = 1; i < 4000; i++) { double t = i / 4000.0, F = lam * pow(1 - t, k), g = pow(t * F / (1 + F), q / 2);
        if (g > best) { best = g; bt = t; } }
    double a = fmax(1e-9, bt - 1.0/4000), b = fmin(1 - 1e-9, bt + 1.0/4000);
    for (int it = 0; it < 100; it++) {        /* golden section, maximise */
        double m1 = a + 0.381966 * (b - a), m2 = b - 0.381966 * (b - a);
        double F1 = lam * pow(1 - m1, k), F2 = lam * pow(1 - m2, k);
        double g1 = pow(m1 * F1 / (1 + F1), q / 2), g2 = pow(m2 * F2 / (1 + F2), q / 2);
        if (g1 > g2) b = m2; else a = m1;
    }
    double t = (a + b) / 2, F = lam * pow(1 - t, k), g = pow(t * F / (1 + F), q / 2);
    if (g < best) g = best;
    return pow(k, q - 1) * g;
}
static uint8_t *DEG; static double *WV, *WW;
static double rho_w(uint64_t nst, uint64_t *rowp, uint32_t *col, uint8_t *mul, double q, double lam, double *alph) {
    alph[0] = 0;
    for (int d = 1; d <= 4; d++) { double x = xiq(q, d, lam); alph[d] = fmax(alph[d - 1], x); }
    double r = 0, rold = -1;
    for (int it = 0; it < 20000; it++) {
        double mx = 0;
        #pragma omp parallel for schedule(static) reduction(max:mx)
        for (long long i = 0; i < (long long)nst; i++) {
            double acc = 0;
            for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += mul[t] * WV[col[t]];
            acc = alph[DEG[i]] * acc + WV[i];
            WW[i] = acc; if (acc > mx) mx = acc;
        }
        #pragma omp parallel for schedule(static)
        for (long long i = 0; i < (long long)nst; i++) WW[i] /= mx;
        double *z = WV; WV = WW; WW = z;
        r = mx - 1;
        if (fabs(r - rold) < 1e-13 && it > 20) break;
        rold = r;
    }
    return r;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pt_auto zd D K [cert] | pt_auto tri K [cert]\n"); return 1; }
    const char *cert = NULL;
    /* PT_BRIDGE contractions would corrupt the incoming steps used by kills: disabled. */
    { const char *ep = getenv("PT_POLICY"); if (ep) POLICY = atoi(ep); if (POLICY) BRIDGE = 0; }
    { const char *ec = getenv("KILL_CTX"); if (ec) { USECTX = 1; int map[3] = {0, 1, 3};
        for (int k = 0; k < 3; k++) { RKC[map[k]][0] = ec[3*k]-'0'; RKC[map[k]][1] = ec[3*k+1]-'0'; RKC[map[k]][3] = ec[3*k+2]-'0'; RKC[map[k]][2] = 9; } } }
    { const char *er = getenv("KILL_RANK"); if (er) { RK[0] = er[0]-'0'; RK[1] = er[1]-'0'; RK[3] = er[2]-'0'; } }
    if (!strcmp(argv[1], "tri")) { LAT_TRI = 1; D = 2; K = atoi(argv[2]); if (argc > 3) cert = argv[3]; }
    else { D = atoi(argv[2]); K = atoi(argv[3]); if (argc > 4) cert = argv[4]; }
    if (LAT_TRI) {
        int v[6][2] = {{1,0},{0,1},{-1,1},{-1,0},{0,-1},{1,-1}};
        NDIR = 6; for (int c = 0; c < 6; c++) { DV[c][0] = v[c][0]; DV[c][1] = v[c][1]; }
        BITS = 3;
    } else {
        NDIR = 2 * D;
        for (int c = 0; c < NDIR; c++) { memset(DV[c], 0, sizeof(DV[c])); DV[c][c / 2] = (c % 2) ? -1 : 1; }
        BITS = (NDIR + 1 <= 7) ? 3 : (NDIR + 1 <= 15) ? 4 : 5;
        if (D != 2) { fprintf(stderr, "pt_kill: Z^2 only\n"); return 1; }
    }
    if (K > 32) { fprintf(stderr, "K too large for 64-bit encoding\n"); return 1; }
    clock_t t0 = clock();

    /* BFS */
    HMASK = (1ULL << hb) - 1;
    HV = malloc((HMASK + 1) * 4); memset(HV, 0xFF, (HMASK + 1) * 4);
    const char *ens = getenv("PT_NSTATES");      /* optional preallocation (expected #states) */
    if (ens) scap = strtoull(ens, NULL, 10) + 16;
    keys = malloc(scap * 8); KEYS = keys;
    rowp = malloc((scap + 1) * 8);
    uint64_t ncap = ens ? 5 * scap : (1 << 18), ntr = 0;
    uint32_t *col = malloc(ncap * 4); uint8_t *mul = malloc(ncap);
    insert_key(0);
    uint32_t *alt = NULL, *alt2 = NULL; uint64_t acap = 0;   /* POLICY: alternative children per transition */
    int s[64];
    for (uint64_t q = 0; q < nst; q++) {
        rowp[q] = ntr;
        int L = dec(keys[q], s);
        uint32_t cc[32]; int cm[32], nc = 0;
        int used = 0;
        if (!LAT_TRI) for (int i = 0; i < L; i++) if (s[i] / 2 + 1 > used) used = s[i] / 2 + 1;
        for (int c = 0; c < NDIR; c++) {
            int m = 1;
            if (L == 0) { if (c != 0) continue; m = 4; }
            uint64_t ck;
            if (!child(s, L, c, &ck)) continue;
            uint32_t idx = insert_key(ck);
            if (POLICY) {                      /* store (PT child, contracted child) without merging */
                /* POLICY 1/2: alternative = contract oldest/newest; 3: both (alt and alt2) */
                uint64_t ck1, ck2;
                if (POLICY == 4) { EXTRA = 1; child(s, L, c, &ck1); EXTRA = 0; ck2 = ck; }
                else { fprintf(stderr, "pt_kill: only PT_POLICY=4 is kill-safe\n"); exit(1); }
                uint32_t idx1 = insert_key(ck1), idx2 = idx;
                if (ntr + nc + 1 > ncap) { ncap += ncap / 2 + 16; col = realloc(col, ncap * 4); mul = realloc(mul, ncap); }
                if (ntr + nc + 1 > acap) { acap = ncap; alt = realloc(alt, acap * 4); alt2 = realloc(alt2, acap * 4); }
                col[ntr + nc] = idx; alt[ntr + nc] = idx1; alt2[ntr + nc] = idx2; mul[ntr + nc] = (uint8_t)m; nc++;
                continue;
            }
            int j; for (j = 0; j < nc; j++) if (cc[j] == idx) { cm[j] += m; break; }
            if (j == nc) { cc[nc] = idx; cm[nc++] = m; }
        }
        if (POLICY) { ntr += nc; continue; }
        if (ntr + nc > ncap) { ncap += ncap / 2; col = realloc(col, ncap * 4); mul = realloc(mul, ncap); }
        for (int j = 0; j < nc; j++) { col[ntr] = cc[j]; mul[ntr++] = (uint8_t)cm[j]; }
    }
    rowp[nst] = ntr;
    free(HV);
    double tb = (double)(clock() - t0) / CLOCKS_PER_SEC;
    if (LAT_TRI) printf("lattice tri"); else printf("lattice Z^%d", D);
    if (BRIDGE) printf(" bridge_mode %d", BRIDGE);
    if (POLICY) printf(" policy_alt %d", POLICY);
    printf(" k %d states %llu transitions %llu build_cpu %.1fs\n", K,
           (unsigned long long)nst, (unsigned long long)ntr, tb);

    /* exact walk counts a_n (n <= K) for validation against c_n */
    {
        uint64_t *v = malloc(nst * 8), *w = malloc(nst * 8);   /* a_n <= 12*11^15 < 2^64 */
        for (uint64_t i = 0; i < nst; i++) v[i] = 1;
        printf("a_n:");
        int nmax = K < 16 ? K : 16;
        for (int n = 1; n <= nmax; n++) {
            #pragma omp parallel for schedule(static)
            for (long long i = 0; i < (long long)nst; i++) {
                uint64_t acc = 0;
                for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += (uint64_t)mul[t] * v[col[t]];
                w[i] = acc;
            }
            uint64_t *tmp = v; v = w; w = tmp;
            printf(" %llu", (unsigned long long)v[0]);
        }
        printf("\n");
        free(v); free(w);
    }

    if (getenv("DUMP")) {   /* dump CSR (rowp, col, mul) for external weighted spectral computations */
        FILE *fo = fopen(getenv("DUMP"), "wb");
        fwrite(&nst, 8, 1, fo); fwrite(&ntr, 8, 1, fo);
        fwrite(rowp, 8, nst + 1, fo); fwrite(col, 4, ntr, fo); fwrite(mul, 1, ntr, fo);
        fclose(fo); printf("dumped\n"); return 0;
    }
    if (getenv("WCERT")) {   /* WCERT="P1 P2 P3 P4": exact certificate rho(diag(P_d/2^40) M) <= 1 - 2^-20 */
        uint64_t P[5] = {0}; sscanf(getenv("WCERT"), "%llu %llu %llu %llu", (unsigned long long *)&P[1], (unsigned long long *)&P[2], (unsigned long long *)&P[3], (unsigned long long *)&P[4]);
        DEG = malloc(nst); WV = malloc(nst * 8); WW = malloc(nst * 8);
        for (uint64_t i = 0; i < nst; i++) { int d = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) d += mul[t];
            if (d > 4) { fprintf(stderr, "degree > 4\n"); return 6; } DEG[i] = (uint8_t)d; WV[i] = 1; }
        double al[5]; for (int d = 0; d <= 4; d++) al[d] = P[d] / 1099511627776.0;
        /* float power iteration on diag(al) M + I */
        double r = 0, rold = -1; int it;
        for (it = 0; it < 50000; it++) {
            double mx = 0;
            #pragma omp parallel for schedule(static) reduction(max:mx)
            for (long long i = 0; i < (long long)nst; i++) {
                double acc = 0;
                for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += mul[t] * WV[col[t]];
                acc = al[DEG[i]] * acc + WV[i]; WW[i] = acc; if (acc > mx) mx = acc;
            }
            #pragma omp parallel for schedule(static)
            for (long long i = 0; i < (long long)nst; i++) WW[i] /= mx;
            double *z = WV; WV = WW; WW = z; r = mx - 1;
            if (fabs(r - rold) < 1e-14 && it > 50) break;
            rold = r;
        }
        printf("weighted float rho %.12f (iters %d)\n", r, it); fflush(stdout);
        /* integer vector, refined so that P_d S_i <= c 2^40 x_i with c = r(1+1e-9) */
        uint64_t *x = (uint64_t *)WW;
        for (uint64_t i = 0; i < nst; i++) x[i] = (uint64_t)floor(WV[i] * 1099511627776.0) + 1;
        u128 CN = (u128)ceil(r * (1 + 1e-9) * 1048576.0);          /* c ~ CN / 2^20 */
        int pass, changed = 1;
        for (pass = 0; pass < 10000 && changed; pass++) {
            changed = 0;
            for (uint64_t i = 0; i < nst; i++) {
                u128 S = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) S += (u128)mul[t] * x[col[t]];
                u128 num = (u128)P[DEG[i]] * S;                         /* need x >= num / (c 2^40) */
                u128 den = CN << 20;                                     /* c 2^40 = CN 2^20 */
                u128 need = (num + den - 1) / den;
                if (need > ((u128)1 << 58)) { pass = 10000; changed = 0; break; }
                if (need > x[i]) { x[i] = (uint64_t)need; changed = 1; }
            }
        }
        printf("refine_passes %d%s\n", pass, changed ? " (not converged)" : "");
        /* exact check against c = 1 - 2^-20 and the exact max ratio (as a double for display) */
        int ok = 1; double worst = 0;
        for (uint64_t i = 0; i < nst; i++) {
            if (x[i] == 0) { ok = 0; break; }
            u128 S = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) S += (u128)mul[t] * x[col[t]];
            u128 lhs = (u128)P[DEG[i]] * S * 1048576u;                  /* P S 2^20 */
            u128 rhs = (u128)1048575u * (((u128)x[i]) << 40);            /* (2^20 - 1) 2^40 x */
            if (lhs > rhs) ok = 0;
            double rr = (double)P[DEG[i]] * (double)S / (1099511627776.0 * (double)x[i]);
            if (rr > worst) worst = rr;
        }
        printf("max_i (A M x)_i / x_i ~ %.12f ; exact check A M x <= (1 - 2^-20) x on ALL states: %s\n", worst, ok ? "PASS" : "FAIL");
        return ok ? 0 : 7;
    }
    if (getenv("WOPT")) {    /* WOPT="q lam_lo lam_hi": secant/bisection for rho = 1 at fixed q, then q scan */
        double q, lo, hi; sscanf(getenv("WOPT"), "%lf %lf %lf", &q, &lo, &hi);
        DEG = malloc(nst); WV = malloc(nst * 8); WW = malloc(nst * 8);
        for (uint64_t i = 0; i < nst; i++) { int d = 0; for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) d += mul[t]; DEG[i] = (uint8_t)d; WV[i] = 1; }
        double al[5];
        double rlo = rho_w(nst, rowp, col, mul, q, lo, al), rhi = rho_w(nst, rowp, col, mul, q, hi, al);
        printf("q %.6f lam %.6f rho %.10f | lam %.6f rho %.10f\n", q, lo, rlo, hi, rhi); fflush(stdout);
        for (int it = 0; it < 30 && hi - lo > 2e-6; it++) {
            double m = lo + (1 - rlo) * (hi - lo) / (rhi - rlo);
            if (m <= lo || m >= hi) m = (lo + hi) / 2;
            double rm = rho_w(nst, rowp, col, mul, q, m, al);
            printf("  lam %.7f rho %.10f alpha %.6f %.6f %.6f %.6f\n", m, rm, al[1], al[2], al[3], al[4]); fflush(stdout);
            if (rm < 1) { lo = m; rlo = rm; } else { hi = m; rhi = rm; }
            if (fabs(rm - 1) < 1e-9) break;
        }
        printf("weighted criterion at q %.6f: rho<1 at lambda %.7f (largest tested)\n", q, lo);
        return 0;
    }
    /* power iteration on M + I */
    if (!cert) { free(keys); keys = NULL; KEYS = NULL; }   /* keys only needed for the cert file */
    double *v = malloc(nst * 8), *w = malloc(nst * 8), lam = 0, lamold = -1;
    for (uint64_t i = 0; i < nst; i++) v[i] = 1.0;
    int it, prnd = 0;
  policy_round:
    lamold = -1;
    for (it = 0; it < 50000; it++) {
        double mx = 0;
        #pragma omp parallel for schedule(static) reduction(max:mx)
        for (long long i = 0; i < (long long)nst; i++) {
            double acc = v[i];
            for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += mul[t] * v[col[t]];
            w[i] = acc; if (acc > mx) mx = acc;
        }
        for (uint64_t i = 0; i < nst; i++) w[i] /= mx;
        double *tmp = v; v = w; w = tmp;
        lam = mx - 1.0;
        if (fabs(lam - lamold) < 1e-14 && it > 50) break;
        lamold = lam;
    }
    if (POLICY) {          /* switch each transition to the child with the smaller Perron coordinate */
        uint64_t sw = 0;
        for (uint64_t t = 0; t < ntr; t++)
        {
            if (v[alt[t]] < v[col[t]] * (1.0 - 1e-12)) { uint32_t z = col[t]; col[t] = alt[t]; alt[t] = z; sw++; }
            if (v[alt2[t]] < v[col[t]] * (1.0 - 1e-12)) { uint32_t z = col[t]; col[t] = alt2[t]; alt2[t] = z; sw++; }
        }
        printf("policy round %d: lam %.12f, switched %llu\n", prnd, lam, (unsigned long long)sw);
        prnd++;
        if (sw && prnd < 40) goto policy_round;
    }
    /* reachable states from the root under the final choice (only these matter for a_n) */
    uint8_t *reach = calloc(nst, 1);
    { uint32_t *st = malloc(nst * 4); uint64_t sp = 0; st[sp++] = 0; reach[0] = 1;
      while (sp) { uint32_t i = st[--sp];
        for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) if (!reach[col[t]]) { reach[col[t]] = 1; st[sp++] = col[t]; } }
      free(st); }
    { uint64_t nr = 0; for (uint64_t i = 0; i < nst; i++) nr += reach[i];
      printf("reachable states %llu\n", (unsigned long long)nr); }
    if (POLICY) {          /* walk counts of the FINAL automaton (must be >= c_n; = c_n for n small) */
        uint64_t *a = malloc(nst * 8), *b = malloc(nst * 8);
        if (a && b) {
            for (uint64_t i = 0; i < nst; i++) a[i] = 1;
            printf("a_n_final:");
            int nmax = K < 13 ? K : 13;
            for (int n = 1; n <= nmax; n++) {
                for (uint64_t i = 0; i < nst; i++) {
                    uint64_t acc = 0;
                    for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += (uint64_t)mul[t] * a[col[t]];
                    b[i] = acc;
                }
                uint64_t *z = a; a = b; b = z;
                printf(" %llu", (unsigned long long)a[0]);
            }
            printf("\n");
        }
        free(a); free(b);
    }
    /* certificate: x = floor(v 2^40) + 1, lam = max (Mx)_s / x_s exactly */
    uint64_t *x = (uint64_t *)w;                     /* reuse w's buffer (same size) */
    for (uint64_t i = 0; i < nst; i++) x[i] = (uint64_t)floor(v[i] * 1099511627776.0) + 1;
    /* Refinement: states whose eigenvector entry underflows (dead ends of the automaton) get
     * x = 1, which can spoil the ratio.  Iterate x <- max(x, ceil(Mx / lam')) with
     * lam' = lam (1 + 1e-10) (as LPN / 2^30) until Mx <= lam' x holds everywhere; x only grows,
     * and the certificate below is checked exactly afterwards whatever happens here. */
    {
        uint64_t LPN = (uint64_t)ceil(lam * (1.0 + 1e-10) * 1073741824.0);
        int pass, changed = 1;
        for (pass = 0; pass < 10000 && changed; pass++) {
            changed = 0;
            for (uint64_t i = 0; i < nst; i++) {
                if (!reach[i]) continue;
                u128 acc = 0;
                for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += (u128)mul[t] * x[col[t]];
                u128 need = ((acc << 30) + LPN - 1) / LPN;
                if (need > ((u128)1 << 58)) { changed = 0; pass = 10000; break; }   /* diverging: stop */
                if (need > x[i]) { x[i] = (uint64_t)need; changed = 1; }
            }
        }
        printf("refine_passes %d%s\n", pass, changed ? " (not converged)" : "");
    }
    uint64_t bn = 0, bd = 1;
    for (uint64_t i = 0; i < nst; i++) {
        if (!reach[i]) continue;
        uint64_t acc = 0;
        for (uint64_t t = rowp[i]; t < rowp[i + 1]; t++) acc += (uint64_t)mul[t] * x[col[t]];
        if ((u128)acc * bd > (u128)bn * x[i]) { bn = acc; bd = x[i]; }
    }
    /* decimal rounded up to 10 places */
    u128 p10 = 10000000000ULL;
    u128 num = (u128)bn * p10, q = num / bd; if (q * bd < num) q++;
    unsigned long long ip = (unsigned long long)(q / p10), fp = (unsigned long long)(q % p10);
    printf("power_iter %d float_lam %.12f\n", it, lam);
    printf("certified mu <= %llu/%llu = %llu.%010llu (rounded up)\n",
           (unsigned long long)bn, (unsigned long long)bd, ip, fp);
    printf("total_cpu %.1fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    if (cert) {
        FILE *fo = fopen(cert, "w");
        fprintf(fo, "# %s k=%d: state_key x_s (key = step codes, %d bits each, oldest first)\n",
                LAT_TRI ? "tri" : "zd", K, BITS);
        for (uint64_t i = 0; i < nst; i++) fprintf(fo, "%llu %llu\n", (unsigned long long)keys[i], (unsigned long long)x[i]);
        fclose(fo);
    }
    return 0;
}
