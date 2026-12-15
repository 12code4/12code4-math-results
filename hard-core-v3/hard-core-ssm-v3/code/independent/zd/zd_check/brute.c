/* brute.c -- brute force with full histories for the recency-frame rank rule on Z^d.
 * usage: brute d K ranks N
 * DFS over all step strings accepted by the UNLUMPED automaton (step_fn), from the origin, up to length N.
 * For each node it tracks the full walk and whether it is a free walk (self-avoiding, no strict kill
 * at an index i >= 1, i <= j-2, with the true full-history context).
 * Reports u_n = #accepted strings of length n (must equal the lumped a_n),
 *         c_n = #free walks of length n (true free-walk counts),
 *         violations = #(free walk, step e) with walk.e free but e rejected (soundness: must be 0).
 */
#include "zdcommon.h"

static int N;
static int S[64];            /* full steps s_1..s_n stored at S[0..n-1] */
static vtx V[64];            /* full vertices v_0..v_n */
static recency RF[64];       /* recency list after steps s_1..s_i, at RF[i] */
static unsigned long long u_cnt[64], c_cnt[64], viol, pairs;

static int free_child(int n, int e) {
    /* walk v_0..v_n (free), new vertex w = v_n + e */
    vtx w = V[n]; vstep(&w, e);
    for (int i = 0; i <= n; i++) if (veq(&w, &V[i])) return 0;
    for (int i = 1; i <= n - 1; i++) {
        int z = vdir(&V[i], &w); if (z < 0) continue;
        int x = S[i]; /* s_{i+1} */
        int turn = (i >= 2) && ((S[i - 2] >> 1) != (S[i - 1] >> 1));
        int cx = rec_code(&RF[i], x), cz = rec_code(&RF[i], z);
        if (cx < 0 || cz < 0) { fprintf(stderr, "internal back dir\n"); exit(3); }
        if (rank_of(turn, cx, RF[i].r) < rank_of(turn, cz, RF[i].r)) return 0;
    }
    return 1;
}

static void dfs(int n, int isfree, const int *t, int L) {
    if (n == N) return;
    for (int e = 0; e < 2 * D; e++) {
        int nt[MAXL + 1], nL, acc;
        if (L == 0) { nt[0] = e; nL = 1; acc = 1; }
        else acc = step_fn(t, L, e, nt, &nL);
        int fc = isfree ? free_child(n, e) : 0;
        if (fc) { pairs++; if (!acc) { viol++; if (viol <= 5) { fprintf(stderr, "VIOLATION: steps"); for (int i = 0; i < n; i++) fprintf(stderr, " %d", S[i]); fprintf(stderr, " + %d\n", e); } } }
        if (!acc) continue;
        u_cnt[n + 1]++; if (fc) c_cnt[n + 1]++;
        S[n] = e; V[n + 1] = V[n]; vstep(&V[n + 1], e);
        RF[n + 1] = RF[n]; rec_push(&RF[n + 1], e);
        dfs(n + 1, fc, nt, nL);
    }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: brute d K ranks N\n"); return 1; }
    D = atoi(argv[1]); K = atoi(argv[2]); if (parse_ranks(argv[3])) return 1; N = atoi(argv[4]);
    build_ck();
    memset(&V[0], 0, sizeof(vtx)); RF[0].r = 0;
    dfs(0, 1, NULL, 0);
    printf("brute d=%d K=%d N=%d ranks=\"%s\"\n", D, K, N, argv[3]);
    printf("u_n (unlumped automaton):"); for (int n = 1; n <= N; n++) printf(" %llu", u_cnt[n]); printf("\n");
    printf("c_n (true free walks)   :"); for (int n = 1; n <= N; n++) printf(" %llu", c_cnt[n]); printf("\n");
    printf("free (walk,child) pairs tested = %llu, soundness violations = %llu\n", pairs, viol);
    return viol ? 2 : 0;
}
