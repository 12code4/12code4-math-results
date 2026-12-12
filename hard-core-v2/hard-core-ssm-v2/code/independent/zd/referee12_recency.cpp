// referee12_recency.cpp -- referee 12 (2026-12-07), written from notes/kill-rule-zd.md
// (sections 2.2, 2.3, 3 "Trimming"/Lemma T, 5) only, before reading pt_kill3r.c etc.
//
// Lumped suffix automaton of the recency-frame rule on Z^3 with "certain kills".
//   directions: code c in 0..5, axis = c>>1, sign = c&1, negation = c^1.
//   stored string: steps t_1..t_L (s[0..L-1]) between stored vertices u_0..u_L.
//   trimming (Lemma T): after appending a step, k* = min{k <= L : (L+1-k) + |u_{L+1}-u_k|_1 <= K}.
//   rejection: R1 (new vertex is stored) or R2 (certain strict kill at stored index 1<=j<=L-1).
//   states: B_3-orbits of stored strings (canonical: axes renamed in order of first use,
//   first use positive) plus root (id 0).  M[s][s'] = number of accepted steps e from the
//   canonical representative of s with tau(sigma.e) in s' (all 6 steps tried one by one,
//   no stabiliser shortcut).
//
// usage: referee12_recency K maxstates log2table [-b N] [-d dumpfile] [-g]
//   env RANKS = 13 integers: turn S F2 B2 F3 B3 O, straight S F2 B2 F3 B3 O P
//   -b N : brute-force soundness test with full histories up to length N
//   -g   : random equivariance self-test of step function
//   -d f : dump automaton (uint64 n, uint64 K, uint8 mul[5n], uint32 tgt[5n])
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cassert>
#include <ctime>
#include <vector>

static int K;
static int RT[6], RS[7];
static const int DX[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};

static inline int rankdir(const int *d, int r, int turn, int x) {
    const int *R = turn ? RT : RS;
    if (x == d[0]) return R[0];
    if (x == (d[0] ^ 1)) { fprintf(stderr, "rank of back direction requested\n"); abort(); }
    for (int k = 1; k < r; k++) {
        if (x == d[k]) return R[2 * k - 1];
        if (x == (d[k] ^ 1)) return R[2 * k];
    }
    if (r == 1) { if (turn) { fprintf(stderr, "turn with r=1\n"); abort(); } return RS[6]; }
    return R[5];
}

// R2 at stored index j (1-based, steps t[0..j-1] precede u_j): is rank(b) < rank(cd) in EVERY
// context compatible with the stored steps?
static bool certain(const int *t, int j, int b, int cd) {
    int d[3], r = 0; unsigned seen = 0;
    for (int i = j - 1; i >= 0; i--) { int ax = t[i] >> 1; if (!((seen >> ax) & 1)) { seen |= 1u << ax; d[r++] = t[i]; } }
    int ua[3], nu = 0;
    for (int ax = 0; ax < 3; ax++) if (!((seen >> ax) & 1)) ua[nu++] = ax;
    int fl_lo, fl_hi; // flags to test
    if (j >= 2) { fl_lo = fl_hi = ((t[j - 2] >> 1) != (t[j - 1] >> 1)) ? 1 : 0; }
    else { fl_lo = 0; fl_hi = 1; }
    for (int fl = fl_lo; fl <= fl_hi; fl++) {
        bool need_nonempty = (j == 1 && fl == 1);
        // extension of length 0
        if (!need_nonempty) {
            if (!(rankdir(d, r, fl, b) < rankdir(d, r, fl, cd))) return false;
        }
        // length 1
        for (int a1 = 0; a1 < nu; a1++) for (int s1 = 0; s1 < 2; s1++) {
            d[r] = ua[a1] * 2 + s1;
            if (!(rankdir(d, r + 1, fl, b) < rankdir(d, r + 1, fl, cd))) return false;
            // length 2
            for (int a2 = 0; a2 < nu; a2++) if (a2 != a1) for (int s2 = 0; s2 < 2; s2++) {
                d[r + 1] = ua[a2] * 2 + s2;
                if (!(rankdir(d, r + 2, fl, b) < rankdir(d, r + 2, fl, cd))) return false;
            }
        }
    }
    return true;
}

// unlumped step function.  s[0..L-1] stored, e new step.  returns -1 if rejected, else new
// stored length, with new stored string in out[].
static int stepfn(const int *s, int L, int e, int *out) {
    int u[40][3];
    u[0][0] = u[0][1] = u[0][2] = 0;
    for (int i = 0; i < L; i++) for (int c = 0; c < 3; c++) u[i + 1][c] = u[i][c] + DX[s[i]][c];
    int w[3]; for (int c = 0; c < 3; c++) w[c] = u[L][c] + DX[e][c];
    // R1
    for (int k = 0; k <= L; k++) if (u[k][0] == w[0] && u[k][1] == w[1] && u[k][2] == w[2]) return -1;
    // R2
    for (int j = 1; j <= L - 1; j++) {
        int dx = w[0] - u[j][0], dy = w[1] - u[j][1], dz = w[2] - u[j][2];
        int ad = abs(dx) + abs(dy) + abs(dz);
        if (ad != 1) continue;
        int cd = dx ? (dx > 0 ? 0 : 1) : dy ? (dy > 0 ? 2 : 3) : (dz > 0 ? 4 : 5);
        if (certain(s, j, s[j], cd)) return -1;
    }
    // trim
    int ks = -1;
    for (int k = 0; k <= L; k++) {
        int q = (L + 1 - k) + abs(w[0] - u[k][0]) + abs(w[1] - u[k][1]) + abs(w[2] - u[k][2]);
        if (q <= K) { ks = k; break; }
    }
    assert(ks >= 0);
    int n = 0;
    for (int i = ks; i < L; i++) out[n++] = s[i];
    out[n++] = e;
    return n;
}

static inline uint64_t canon_key(const int *s, int L) {
    int map[3] = {-1, -1, -1}, flip[3] = {0, 0, 0}, used = 0;
    uint64_t key = (uint64_t)L;
    for (int i = 0; i < L; i++) {
        int ax = s[i] >> 1, sg = s[i] & 1;
        if (map[ax] < 0) { map[ax] = used++; flip[ax] = sg; }
        int c = map[ax] * 2 + (sg ^ flip[ax]);
        key |= (uint64_t)c << (5 + 3 * i);
    }
    return key;
}
static inline int decode(uint64_t key, int *s) {
    int L = key & 31;
    for (int i = 0; i < L; i++) s[i] = (key >> (5 + 3 * i)) & 7;
    return L;
}

static uint64_t *keys; static uint32_t *tab; static uint64_t tmask; static uint64_t nst, maxst;
static uint32_t *tgt; static uint8_t *mul;

static inline uint64_t hsh(uint64_t x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ull; x ^= x >> 32; return x; }
static inline uint32_t lookup(uint64_t key, bool insert) {
    uint64_t h = hsh(key) & tmask;
    for (;;) {
        uint32_t id = tab[h];
        if (id == 0xFFFFFFFFu) {
            if (!insert) return 0xFFFFFFFFu;
            if (nst >= maxst) { fprintf(stderr, "maxstates exceeded\n"); exit(2); }
            keys[nst] = key; tab[h] = (uint32_t)nst; return (uint32_t)nst++;
        }
        if (keys[id] == key) return id;
        h = (h + 1) & tmask;
    }
}

// ---------- brute force with full history ----------
static int bN; static int bv[40][3]; static int bs[40]; static int brank[40][6];
static uint64_t bcnt[40], bacc_extra[40];
static bool have_auto;
static void full_ranks(int i) { // ranks at v_i (i>=1) from full history bs[0..i-1]
    int d[3], r = 0; unsigned seen = 0;
    for (int k = i - 1; k >= 0; k--) { int ax = bs[k] >> 1; if (!((seen >> ax) & 1)) { seen |= 1u << ax; d[r++] = bs[k]; } }
    int fl = (i >= 2 && (bs[i - 2] >> 1) != (bs[i - 1] >> 1)) ? 1 : 0;
    for (int x = 0; x < 6; x++) brank[i][x] = (x == (d[0] ^ 1)) ? -999 : rankdir(d, r, fl, x);
}
static void brute(int n, const int *st, int L) { // walk v_0..v_n, stored string st (unlumped)
    bcnt[n]++;
    if (n == bN) return;
    uint32_t sid = 0;
    if (have_auto) { if (n > 0) { sid = lookup(canon_key(st, L), false); if (sid == 0xFFFFFFFFu) { printf("BRUTE FAIL: stored string not a state, n=%d\n", n); exit(3); } } }
    for (int e = 0; e < 6; e++) {
        int w[3]; for (int c = 0; c < 3; c++) w[c] = bv[n][c] + DX[e][c];
        bool sa = true;
        for (int k = 0; k <= n && sa; k++) if (bv[k][0] == w[0] && bv[k][1] == w[1] && bv[k][2] == w[2]) sa = false;
        bool child = sa;
        if (child) for (int i = 1; i <= n - 1; i++) {
            int dx = w[0] - bv[i][0], dy = w[1] - bv[i][1], dz = w[2] - bv[i][2];
            if (abs(dx) + abs(dy) + abs(dz) != 1) continue;
            int cd = dx ? (dx > 0 ? 0 : 1) : dy ? (dy > 0 ? 2 : 3) : (dz > 0 ? 4 : 5);
            if (brank[i][bs[i]] < brank[i][cd]) { child = false; break; }
        }
        int out[40]; int L2;
        if (n == 0) { out[0] = e; L2 = 1; }
        else L2 = stepfn(st, L, e, out);
        if (!child) { if (L2 >= 0 && n > 0) bacc_extra[n + 1]++; continue; }
        if (L2 < 0) { printf("BRUTE FAIL: child rejected at n=%d\n", n); exit(3); }
        if (have_auto) {
            uint32_t tid = lookup(canon_key(out, L2), false);
            bool ok = false;
            if (tid != 0xFFFFFFFFu) for (int k = 0; k < 5; k++) if (mul[5ull * sid + k] && tgt[5ull * sid + k] == tid) ok = true;
            if (!ok) { printf("BRUTE FAIL: transition missing in lumped automaton n=%d\n", n); exit(3); }
        }
        for (int c = 0; c < 3; c++) bv[n + 1][c] = w[c];
        bs[n] = e;
        full_ranks(n + 1);
        brute(n + 1, out, L2);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    K = atoi(argv[1]); maxst = strtoull(argv[2], 0, 10); int lg = atoi(argv[3]);
    int bruteN = 0; const char *dump = 0; bool gtest = false;
    for (int i = 4; i < argc; i++) {
        if (!strcmp(argv[i], "-b")) bruteN = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-d")) dump = argv[++i];
        else if (!strcmp(argv[i], "-g")) gtest = true;
    }
    const char *rk = getenv("RANKS");
    if (!rk) { fprintf(stderr, "RANKS not set\n"); return 1; }
    {
        int v[13];
        if (sscanf(rk, "%d %d %d %d %d %d %d %d %d %d %d %d %d", v, v+1, v+2, v+3, v+4, v+5, v+6, v+7, v+8, v+9, v+10, v+11, v+12) != 13) { fprintf(stderr, "bad RANKS\n"); return 1; }
        for (int i = 0; i < 6; i++) RT[i] = v[i];
        for (int i = 0; i < 7; i++) RS[i] = v[6 + i];
    }
    assert(K >= 2 && K <= 18);
    printf("K=%d ranks turn S,F2,B2,F3,B3,O = %d %d %d %d %d %d ; straight S,F2,B2,F3,B3,O,P = %d %d %d %d %d %d %d\n", K, RT[0], RT[1], RT[2], RT[3], RT[4], RT[5], RS[0], RS[1], RS[2], RS[3], RS[4], RS[5], RS[6]);
    clock_t t0 = clock();
    tmask = (1ull << lg) - 1;
    tab = (uint32_t *)malloc(sizeof(uint32_t) << lg); memset(tab, 0xFF, sizeof(uint32_t) << lg);
    keys = (uint64_t *)malloc(8 * maxst);
    tgt = (uint32_t *)calloc(5 * maxst, 4); mul = (uint8_t *)calloc(5 * maxst, 1);
    if (!tab || !keys || !tgt || !mul) { fprintf(stderr, "alloc\n"); return 2; }
    nst = 0;
    lookup(0, true); // root, key 0 (L=0)
    {   // root: all six steps accepted, lead to [e]
        for (int e = 0; e < 6; e++) {
            int o[1] = {e}; uint32_t t = lookup(canon_key(o, 1), true);
            int k; for (k = 0; k < 5; k++) { if (mul[k] && tgt[k] == t) { mul[k]++; break; } if (!mul[k]) { tgt[k] = t; mul[k] = 1; break; } }
            assert(k < 5);
        }
    }
    uint64_t maxL = 0;
    for (uint64_t id = 1; id < nst; id++) {
        int s[40], out[40]; int L = decode(keys[id], s);
        if ((uint64_t)L > maxL) maxL = L;
        for (int e = 0; e < 6; e++) {
            int L2 = stepfn(s, L, e, out);
            if (L2 < 0) continue;
            uint32_t t = lookup(canon_key(out, L2), true);
            int k; for (k = 0; k < 5; k++) { if (mul[5 * id + k] && tgt[5 * id + k] == t) { mul[5 * id + k]++; break; } if (!mul[5 * id + k]) { tgt[5 * id + k] = t; mul[5 * id + k] = 1; break; } }
            if (k >= 5) { fprintf(stderr, "more than 5 targets\n"); return 2; }
        }
    }
    uint64_t ntr = 0, degc[8] = {0}, summ = 0;
    for (uint64_t id = 0; id < nst; id++) {
        int dg = 0;
        for (int k = 0; k < 5; k++) if (mul[5 * id + k]) { ntr++; dg += mul[5 * id + k]; if (tgt[5 * id + k] == 0) { fprintf(stderr, "transition into root\n"); return 2; } }
        if (id > 0) { assert(dg <= 5); degc[dg]++; }
        summ += dg;
    }
    printf("states incl. root = %llu\n", (unsigned long long)nst);
    printf("transitions (distinct (state,target) pairs, incl. the root's 1) = %llu ; sum of multiplicities = %llu\n", (unsigned long long)ntr, (unsigned long long)summ);
    printf("non-root states by out-degree 0..5: %llu %llu %llu %llu %llu %llu ; root degree %d\n", (unsigned long long)degc[0], (unsigned long long)degc[1], (unsigned long long)degc[2], (unsigned long long)degc[3], (unsigned long long)degc[4], (unsigned long long)degc[5], (int)mul[0]);
    printf("max stored length = %llu ; build time %.1f s\n", (unsigned long long)maxL, (double)(clock() - t0) / CLOCKS_PER_SEC);
    fflush(stdout);
    {   // walk counts
        uint64_t *a = (uint64_t *)calloc(nst, 8), *b = (uint64_t *)calloc(nst, 8);
        a[0] = 1;
        printf("a_n (n=1..%d):", K);
        for (int n = 1; n <= K; n++) {
            memset(b, 0, 8 * nst);
            for (uint64_t id = 0; id < nst; id++) if (a[id]) for (int k = 0; k < 5; k++) if (mul[5 * id + k]) b[tgt[5 * id + k]] += a[id] * mul[5 * id + k];
            uint64_t tot = 0; for (uint64_t id = 0; id < nst; id++) tot += b[id];
            printf(" %llu", (unsigned long long)tot);
            uint64_t *t = a; a = b; b = t;
        }
        printf("\n"); free(a); free(b); fflush(stdout);
    }
    if (gtest) {   // equivariance of the unlumped step function under random signed permutations
        uint64_t seed = 12345, tests = 0;
        for (uint64_t id = 1; id < nst; id += 1 + nst / 200000) {
            int s[40], gs[40], o1[40], o2[40]; int L = decode(keys[id], s);
            seed = hsh(seed + id);
            int perm[3] = {0, 1, 2}; int r1 = seed % 3, r2 = 1 + (seed >> 8) % 2;
            int tmp = perm[0]; perm[0] = perm[r1]; perm[r1] = tmp; tmp = perm[1]; perm[1] = perm[r2]; perm[r2] = tmp;
            int sg[3] = {(int)(seed >> 16) & 1, (int)(seed >> 17) & 1, (int)(seed >> 18) & 1};
            #define G(c) (perm[(c) >> 1] * 2 + (((c) & 1) ^ sg[(c) >> 1]))
            for (int i = 0; i < L; i++) gs[i] = G(s[i]);
            for (int e = 0; e < 6; e++) {
                int L1 = stepfn(s, L, e, o1), L2 = stepfn(gs, L, G(e), o2);
                bool ok = (L1 == L2);
                if (ok && L1 >= 0) for (int i = 0; i < L1; i++) if (G(o1[i]) != o2[i]) ok = false;
                if (!ok) { printf("EQUIVARIANCE FAIL\n"); return 3; }
                tests++;
            }
        }
        printf("equivariance self-test: %llu (state,step) pairs OK\n", (unsigned long long)tests);
    }
    if (bruteN) {
        bN = bruteN; have_auto = true;
        memset(bv, 0, sizeof bv);
        brute(0, 0, 0);
        printf("brute force (full history, strict kills) OK up to n=%d: every walk of T^rho and each of its T^rho-children accepted by the unlumped step function and present in the lumped automaton\n", bN);
        printf("c_n (n=0..%d):", bN); for (int n = 0; n <= bN; n++) printf(" %llu", (unsigned long long)bcnt[n]); printf("\n");
        printf("extra accepted steps from T^rho nodes that are not T^rho children, by child length:"); for (int n = 2; n <= bN; n++) printf(" %llu", (unsigned long long)bacc_extra[n]); printf("\n");
    }
    if (dump) {
        FILE *f = fopen(dump, "wb"); uint64_t h[2] = {nst, (uint64_t)K};
        fwrite(h, 8, 2, f); fwrite(mul, 1, 5 * nst, f); fwrite(tgt, 4, 5 * nst, f); fclose(f);
        printf("dumped to %s\n", dump);
    }
    printf("total time %.1f s\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
