/* pt_kill3d.c -- hard-core project (2026-12-07, Opus lead, Z^4-Z^6 push): pt_kill3r.c with the recency-frame rule
 * given separate ranks for every recency position k = 2..d (pt_kill3r.c shares the F3/B3 ranks for k >= 3).
 *   KILLRD = 4d+1 integers: turn block  S F2 B2 F3 B3 ... Fd Bd U   (2d entries),
 *                           straight block S F2 B2 ... Fd Bd O P     (2d+1 entries; O: >= 2 axes used, P: one axis).
 *   For d = 3 the layout is that of KILLR (13 integers) and the program is pt_kill3r.c.
 *   Everything else (certain kills over all compatible extensions, trimming, canonical form, VALN soundness test,
 *   DUMP for w_check.c) is unchanged from pt_kill3r.c.
 * --- pt_kill3r.c header follows --- */
/* pt_kill3r.c -- hard-core project (2026-12-07, Fable kill-rule prover): pt_kill3.c plus the RECENCY-FRAME rule
 * (notes/kill-rule-zd.md, Section 5).  Exploratory: measures what a longer look-back buys at small K.
 * Rule at v_i (i >= 1), history steps s_1..s_i, a = s_i: list the axes in order of most recent use,
 *   d_1 = a, d_2 = most recent step on another axis, d_3 = most recent step on a third axis, ...
 *   classes of the non-back directions: S = d_1; F_k = d_k, B_k = -d_k (k >= 2; k >= 3 share the F3/B3 ranks);
 *   U = directions on axes never used (tied; called O if >= 2 axes were used, P if only one).
 *   context flag: turn (s_{i-1} not parallel to a) or straight (s_{i-1} = a, or i = 1).
 *   KILLR="tS tF2 tB2 tF3 tB3 tO  sS sF2 sB2 sF3 sB3 sO sP" (13 integer ranks; t = turn, s = straight).
 *   pt_kill3's rule "3 0 1 2 1 0" is KILLR="3 0 1 2 2 2  1 0 0 0 0 0 0".
 * Automaton: a kill at stored vertex j is applied only if the strict rank inequality holds for EVERY history
 *   compatible with the stored steps (Lemma A, sound rejection): the unseen axes may be unused or used with either
 *   sign in any recency order, and for j = 1 the previous step may be a (straight), a turn, or absent.
 * VALN=n: brute force with the full history: c_n, and an assertion that every true free walk is accepted by the
 *   raw (unlumped) suffix automaton step function (soundness test).
 * --- pt_kill3.c header follows --- */
/* pt_kill3.c -- hard-core project (2026-12-07, Opus lead, hard-core in 3D): pt_auto_w.c plus hard-core kills
 * on Z^d, d >= 3 (free walks of a history-dependent Weitz tree, cf. [HC] Sections 2 and 5).
 * Order rule at a walk vertex v_i (i >= 1), incoming step a = v_i - v_{i-1}, previous step a' = v_{i-1} - v_{i-2}:
 *   frame context (i >= 2 and a' perpendicular to a): the other edges get the classes
 *       S (= a, straight), F (= a', staircase), B (= -a', U-turn), O (the remaining 2(d-2) directions, tied);
 *   no-frame context (i = 1, or a' = a): S, P (the 2(d-1) perpendicular directions, tied).
 *   KILL3="rS rF rB rO rS0 rP" gives the ranks (integers).  A walk dies at v_j if some v_i, 1 <= i <= j-2,
 *   is adjacent to v_j and rank_i(exit v_{i+1}) < rank_i(v_j) STRICTLY.  Ties never kill, so the true order
 *   (any refinement of the ranks that breaks ties) kills at least these walks: the automaton covers its tree.
 *   The classes are invariant under the full hyperoctahedral group, so the usual canonical form is kept.
 *   In the automaton a kill at stored vertex j needs v_{j-1}, v_j, v_{j+1} stored; if v_{j-2} is not stored
 *   the kill is applied only if it holds in every possible context (no frame, or a' any non-back direction).
 *   VALN=n: brute-force free-walk counts c_n (full walk, from the origin) for n <= VALN, for comparison with a_n.
 * Without KILL3 it is pt_auto_w.c.
 * --- pt_auto_w.c header follows ---
/* pt_auto_w.c -- hard-core project (2026-12-04): saw-connective/src/pt_auto.c (unchanged) plus a DUMP=file mode
 * that writes the CSR automaton for src/w_check.c. Plain SAW automaton (no hard-core kills): a superset of the
 * free walks, so valid for the weighted criterion.
 */
/* pt_auto.c -- Poenitz-Tittmann finite-memory automaton for SAW upper bounds,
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
static uint64_t enc(const int *s, int L) {
    uint64_t x = 0;
    for (int i = 0; i < L; i++) x = (x << BITS) | (uint64_t)(s[i] + 1);
    return x;
}
static int dec(uint64_t x, int *s) {
    int tmp[64], L = 0;
    uint64_t m = (1ULL << BITS) - 1;
    while (x) { tmp[L++] = (int)(x & m) - 1; x >>= BITS; }
    for (int i = 0; i < L; i++) s[i] = tmp[L - 1 - i];
    return L;
}

static int KILL = 0, RK3[6]; static long long NKILL = 0;
/* rank of direction d at a vertex with incoming step a and previous step ap (-1: none) */
static int rnk(int ap, int a, int d) {
    int frame = ap >= 0 && ap / 2 != a / 2;
    if (!frame) return d == a ? RK3[4] : RK3[5];
    return d == a ? RK3[0] : d == ap ? RK3[1] : d == (ap ^ 1) ? RK3[2] : RK3[3];
}

static int KILLR = 0, RKR[64];
/* recency-frame rank of direction x after history h[0..m-1] (m >= 1, a = h[m-1]) */
static int rnkR(const int *h, int m, int x) {
    int a = h[m - 1];
    int turn = m >= 2 && h[m - 2] / 2 != a / 2;
    const int *R = RKR + (turn ? 0 : 2 * D);
    if (x == a) return R[0];
    int seen[16], ns = 0, k = 1; seen[ns++] = a / 2;
    for (int i = m - 2; i >= 0; i--) {
        int ax = h[i] / 2, f = 0;
        for (int q = 0; q < ns; q++) if (seen[q] == ax) f = 1;
        if (f) continue;
        seen[ns++] = ax; k++;
        if (x / 2 == ax) return R[1 + 2 * (k - 2) + (x != h[i])];
    }
    return (ns >= 2 || turn) ? R[2 * D - 1] : RKR[4 * D];
}
/* certain kill: rank(b) < rank(c) at the vertex after stored steps st[0..m-1], for every compatible history */
static int certain(const int *st, int m, int b, int c) {
    int unseen[16], nu = 0, h[80];
    for (int ax = 0; ax < D; ax++) { int f = 0; for (int i = 0; i < m; i++) if (st[i] / 2 == ax) f = 1; if (!f) unseen[nu++] = ax; }
    /* prefixes: ordered sequences of distinct unseen axes with signs, length 0..nu, optionally followed by a */
    int idx[16], len;
    for (len = 0; len <= nu; len++) {
        /* enumerate injective maps positions 0..len-1 -> unseen axes, and sign masks */
        int tot = 1; for (int i = 0; i < len; i++) tot *= nu;
        for (int code = 0; code < tot; code++) {
            int z = code, ok = 1;
            for (int i = 0; i < len; i++) { idx[i] = z % nu; z /= nu; for (int q = 0; q < i; q++) if (idx[q] == idx[i]) ok = 0; }
            if (!ok) continue;
            for (int sg = 0; sg < (1 << len); sg++)
                for (int extra = 0; extra <= (m == 1); extra++) {
                    int n = 0;
                    for (int i = 0; i < len; i++) h[n++] = 2 * unseen[idx[i]] + ((sg >> i) & 1);
                    if (extra) h[n++] = st[0];
                    for (int i = 0; i < m; i++) h[n++] = st[i];
                    if (!(rnkR(h, n, b) < rnkR(h, n, c))) return 0;
                }
        }
    }
    return 1;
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
    if (LAT_TRI) return canon_tri(s, L);
    canon_zd(s, L);
    return enc(s, L);
}

/* child of state (s,L) under direction c; returns 0 if forbidden */
static int RAWN, RAWT[64];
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
    if (KILL) {                       /* hard-core kills: new vertex u = DV[c] next to stored vertex j */
        for (int j = 1; j <= L - 1; j++) {
            int nd = 0, cd = -1, ok = 1;
            for (int i = 0; i < D; i++) { int z = DV[c][i] - pos[j][i]; if (z) { nd++; if (z == 1 || z == -1) cd = 2 * i + (z < 0); else ok = 0; } }
            if (!ok || nd != 1) continue;
            int a = s[j - 1], b = s[j];
            if (KILLR) { if (certain(s, j, b, cd)) { NKILL++; return 0; } continue; }
            if (j >= 2) { if (rnk(s[j - 2], a, b) < rnk(s[j - 2], a, cd)) { NKILL++; return 0; } }
            else {
                int all = rnk(-1, a, b) < rnk(-1, a, cd);
                for (int ap = 0; ap < NDIR && all; ap++) if (ap != (a ^ 1)) all = rnk(ap, a, b) < rnk(ap, a, cd);
                if (all) { NKILL++; return 0; }
            }
        }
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
    RAWN = n - st; memcpy(RAWT, t + st, sizeof(int) * (n - st));
    if (out) *out = canon(t + st, n - st);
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

/* brute force: free walks from the origin, full history */
static int BW[64][16], BS[64]; static long long BC[64]; static int BN;
static int BSUF[64][64], BSL[64];   /* raw stored suffix of the automaton along the brute-force walk */
static void brec(int n) {
    BC[n]++;
    if (n == BN) return;
    for (int c = 0; c < NDIR; c++) {
        int u[16]; for (int i = 0; i < D; i++) u[i] = BW[n][i] + DV[c][i];
        int bad = 0;
        for (int j = 0; j <= n && !bad; j++) {
            int nd = 0, cd = -1, eq = 1;
            for (int i = 0; i < D; i++) { int z = u[i] - BW[j][i]; if (z) { eq = 0; nd += abs(z); if (abs(z) == 1) cd = 2 * i + (z < 0); } }
            if (eq) { bad = 1; break; }
            if (KILL && nd == 1 && j >= 1 && j <= n - 1) {
                int ap = j >= 2 ? BS[j - 2] : -1;
                if (KILLR) { if (rnkR(BS, j, BS[j]) < rnkR(BS, j, cd)) bad = 1; }
                else if (rnk(ap, BS[j - 1], BS[j]) < rnk(ap, BS[j - 1], cd)) bad = 1;
            }
        }
        if (bad) continue;
        if (!child(BSUF[n], BSL[n], c, NULL)) { fprintf(stderr, "SOUNDNESS FAILURE at n=%d\n", n); exit(9); }
        BSL[n + 1] = RAWN; memcpy(BSUF[n + 1], RAWT, sizeof(int) * RAWN);
        BS[n] = c; memcpy(BW[n + 1], u, sizeof(u));
        brec(n + 1);
    }
}
static void valn(int n) {
    BN = n; memset(BW[0], 0, sizeof(BW[0])); memset(BC, 0, sizeof(BC)); BSL[0] = 0; brec(0); NKILL = 0;
    printf("c_n(brute):"); for (int i = 1; i <= n; i++) printf(" %lld", BC[i]); printf("\n");
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pt_auto zd D K [cert] | pt_auto tri K [cert]\n"); return 1; }
    const char *cert = NULL;
    { const char *eb = getenv("PT_BRIDGE"); if (eb) BRIDGE = atoi(eb); }
    { const char *ep = getenv("PT_POLICY"); if (ep) POLICY = atoi(ep); if (POLICY) BRIDGE = 0; }
    if (getenv("KILL3")) { KILL = 1; sscanf(getenv("KILL3"), "%d %d %d %d %d %d", RK3, RK3+1, RK3+2, RK3+3, RK3+4, RK3+5); }
    if (!strcmp(argv[1], "tri")) { LAT_TRI = 1; D = 2; K = atoi(argv[2]); if (argc > 3) cert = argv[3]; }
    else { D = atoi(argv[2]); K = atoi(argv[3]); if (argc > 4) cert = argv[4]; }
    if (getenv("KILLRD")) { KILL = 1; KILLR = 1; const char *e = getenv("KILLRD"); char *q; for (int i = 0; i < 4 * D + 1; i++) { RKR[i] = (int)strtol(e, &q, 10); if (q == e) { fprintf(stderr, "KILLRD needs 4d+1 integers\n"); exit(2); } e = q; } }
    if (LAT_TRI) {
        int v[6][2] = {{1,0},{0,1},{-1,1},{-1,0},{0,-1},{1,-1}};
        NDIR = 6; for (int c = 0; c < 6; c++) { DV[c][0] = v[c][0]; DV[c][1] = v[c][1]; }
        BITS = 3;
    } else {
        NDIR = 2 * D;
        for (int c = 0; c < NDIR; c++) { memset(DV[c], 0, sizeof(DV[c])); DV[c][c / 2] = (c % 2) ? -1 : 1; }
        BITS = (NDIR + 1 <= 7) ? 3 : (NDIR + 1 <= 15) ? 4 : 5;
        if (D < 2 || D > 12) { fprintf(stderr, "need 2 <= D <= 12\n"); return 1; }
    }
    if ((K - 1) * BITS > 64) { fprintf(stderr, "K too large for 64-bit encoding\n"); return 1; }
    clock_t t0 = clock();
    if (getenv("VALN") && !LAT_TRI) { valn(atoi(getenv("VALN"))); }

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
            if (!LAT_TRI) {
                int a = c / 2;
                if (a > used) continue;                 /* fresh axes represented by axis `used`, + */
                if (a == used) { if (c % 2) continue; m = 2 * (D - used); }
            }
            uint64_t ck;
            if (!child(s, L, c, &ck)) continue;
            uint32_t idx = insert_key(ck);
            if (POLICY) {                      /* store (PT child, contracted child) without merging */
                /* POLICY 1/2: alternative = contract oldest/newest; 3: both (alt and alt2) */
                uint64_t ck1, ck2;
                BRIDGE = (POLICY == 2) ? 2 : 1; child(s, L, c, &ck1);
                BRIDGE = 2; child(s, L, c, &ck2); BRIDGE = 0;
                uint32_t idx1 = insert_key(ck1), idx2 = (POLICY == 3) ? insert_key(ck2) : idx;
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
    if (getenv("FLOATONLY")) setvbuf(stdout, NULL, _IOLBF, 0);
    printf(" kills %lld k %d states %llu transitions %llu build_cpu %.1fs\n", NKILL, K,
           (unsigned long long)nst, (unsigned long long)ntr, tb);
    if (getenv("DUMP")) {   /* hard-core project: CSR dump for src/w_check.c (degree-weighted SSM criterion) */
        FILE *fo = fopen(getenv("DUMP"), "wb");
        fwrite(&nst, 8, 1, fo); fwrite(&ntr, 8, 1, fo);
        fwrite(rowp, 8, nst + 1, fo); fwrite(col, 4, ntr, fo); fwrite(mul, 1, ntr, fo);
        fclose(fo); printf("dumped\n"); return 0;
    }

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
    if (getenv("FLOATONLY")) { printf("float_lam %.9f\n", lam); return 0; }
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
