/* referee13-randwalk.c -- referee 13 (2026-12-07): random long free walks vs the checker's step function.
 * Build: gcc -O2 -o /tmp/r13rw referee13-randwalk.c -lm   (from this directory: includes ../zdcommon.h)
 * Usage: r13rw d K "ranks" nwalks maxlen seed
 * The free-walk test (self-avoidance + strict kills at 1 <= i <= n-1 with the TRUE full-history recency
 * context) is written here from notes/kill-rule-zd.md section 5 only, with its own recency/class code;
 * only step_fn (the object under test: R1, certain-kill R2, trimming) is taken from ../zdcommon.h.
 * Each walk grows by a uniform choice among its free children; at every step EVERY free child must be
 * accepted by step_fn from the current trimmed string (soundness, Lemma B). Long walks make trimming drop
 * many contexts and exercise extensions of length >= 2, which short brute-force walks rarely reach. */
#include "../zdcommon.h"

#define MAXN 1024
static int Sx[MAXN];          /* steps s_1..s_n at Sx[0..n-1] */
static int Vc[MAXN + 1][MAXD];
static int rl[MAXN + 1][MAXD], rn[MAXN + 1];   /* recency list after i steps (own code) */

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }

static void own_push(int i, int dir) {     /* rl[i] from rl[i-1] and step dir */
    int k = 0; rl[i][k++] = dir;
    for (int a = 0; a < rn[i - 1]; a++) if ((rl[i - 1][a] >> 1) != (dir >> 1)) rl[i][k++] = rl[i - 1][a];
    rn[i] = k;
}
/* rank of direction z at v_i (i >= 1) by the rule of notes section 5 */
static int own_rank(int i, int z) {
    int turn = (i >= 2) && ((Sx[i - 2] >> 1) != (Sx[i - 1] >> 1));
    int r = rn[i], code = -1;
    for (int k = 0; k < r; k++) if ((rl[i][k] >> 1) == (z >> 1)) {
        if (k == 0) { if (z != rl[i][0]) { fprintf(stderr, "back\n"); exit(4); } code = 0; }
        else code = (z == rl[i][k]) ? 2 * (k + 1) - 3 : 2 * (k + 1) - 2;
        break;
    }
    if (turn) return RT[code < 0 ? 2 * D - 1 : code];
    if (code < 0) return r >= 2 ? RS[2 * D - 1] : RS[2 * D];
    return RS[code];
}
static int is_free_child(int n, int e) {
    int w[MAXD]; for (int a = 0; a < D; a++) w[a] = Vc[n][a];
    w[e >> 1] += (e & 1) ? -1 : 1;
    for (int i = 0; i <= n; i++) { int eq = 1; for (int a = 0; a < D; a++) if (Vc[i][a] != w[a]) { eq = 0; break; } if (eq) return 0; }
    for (int i = 1; i <= n - 1; i++) {
        int diff = 0, ax = -1, sg = 0, ok = 1;
        for (int a = 0; a < D; a++) { int t = w[a] - Vc[i][a]; if (!t) continue; if (ax >= 0 || (t != 1 && t != -1)) { ok = 0; break; } ax = a; sg = (t == -1); diff = 1; }
        if (!ok || !diff) continue;
        int z = 2 * ax + sg;
        if (own_rank(i, Sx[i]) < own_rank(i, z)) return 0;   /* strict kill at i */
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: r13rw d K ranks nwalks maxlen seed\n"); return 1; }
    D = atoi(argv[1]); K = atoi(argv[2]); if (parse_ranks(argv[3])) return 1;
    long nw = atol(argv[4]); int maxlen = atoi(argv[5]); rs ^= (uint64_t)atoll(argv[6]) * 0x9E3779B97F4A7C15ULL;
    if (maxlen >= MAXN) maxlen = MAXN - 1;
    BITS = 4; build_ck();
    long long tested = 0, viol = 0, steps = 0, trimmed_ctx = 0; long stuck = 0;
    for (long wk = 0; wk < nw; wk++) {
        int t[MAXL + 2], L = 0, n = 0;
        memset(Vc[0], 0, sizeof Vc[0]); rn[0] = 0;
        while (n < maxlen) {
            int fr[2 * MAXD], nf = 0;
            for (int e = 0; e < 2 * D; e++) if (is_free_child(n, e)) {
                fr[nf++] = e; tested++;
                int nt[MAXL + 2], nL, acc = 1;
                if (L > 0) acc = step_fn(t, L, e, nt, &nL);
                if (!acc) { viol++; if (viol < 5) fprintf(stderr, "VIOLATION walk %ld n=%d e=%d\n", wk, n, e); }
            }
            if (!nf) { stuck++; break; }
            int e = fr[xr() % nf];
            int nt[MAXL + 2], nL;
            if (L == 0) { nt[0] = e; nL = 1; } else if (!step_fn(t, L, e, nt, &nL)) break; /* already counted */
            if (nL < n + 1) trimmed_ctx++;
            memcpy(t, nt, sizeof(int) * nL); L = nL;
            Sx[n] = e; for (int a = 0; a < D; a++) Vc[n + 1][a] = Vc[n][a]; Vc[n + 1][e >> 1] += (e & 1) ? -1 : 1;
            own_push(n + 1, e); n++; steps++;
        }
    }
    printf("r13rw d=%d K=%d ranks=\"%s\" walks=%ld maxlen=%d: steps %lld, free children tested %lld, trapped walks %ld, steps with trimmed memory %lld\n",
           D, K, argv[3], nw, maxlen, steps, tested, stuck, trimmed_ctx);
    printf("  soundness violations (free child rejected by step_fn): %lld\n", viol);
    return viol ? 2 : 0;
}
